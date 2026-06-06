################################################################################
# 03_elyP1_define_intergenic_regions.R
# REDO3: FASTA path fix + grouped-summary type fix
#
# Paper 1_thesis / Ely P1 / Caulobacter conserved intergenic hairpin structures
#
# PURPOSE
#   Define the full intergenic opportunity space from validated Caulobacter
#   genomes and parsed GenBank features.
#
# POTATO-MODE GUARDRAIL
#   This script defines INTERGENIC REGIONS only.
#   It does NOT define repeats.
#   It does NOT define hairpins.
#   It does NOT claim function.
#   It does NOT claim phage-host causality.
#
#   Repeats will be defined in Script 04 by self-BLAST of the intergenic
#   sequences against themselves. Hairpin-forming repeat candidates will be
#   defined after that.
#
# INPUTS FROM PRIOR SCRIPTS
#   outputs_elyP1_paper1_thesis/02_annotations/genome_feature_parts_all.csv
#   outputs_elyP1_paper1_thesis/02_annotations/genome_features_compact.csv
#   outputs_elyP1_paper1_thesis/01_genome_qc/genome_manifest_validated.csv
#
# OUTPUTS
#   outputs_elyP1_paper1_thesis/03_intergenic/intergenic_regions_all.csv
#   outputs_elyP1_paper1_thesis/03_intergenic/intergenic_regions_compact.csv
#   outputs_elyP1_paper1_thesis/03_intergenic/intergenic_sequences_all.fasta
#   outputs_elyP1_paper1_thesis/03_intergenic/intergenic_sequences_by_genome/*.fasta
#   outputs_elyP1_paper1_thesis/03_intergenic/occupied_intervals_merged_all.csv
#   outputs_elyP1_paper1_thesis/03_intergenic/intergenic_summary_by_genome.csv
#   outputs_elyP1_paper1_thesis/03_intergenic/intergenic_length_threshold_summary.csv
#   outputs_elyP1_paper1_thesis/03_intergenic/intergenic_qc_summary.csv
#   outputs_elyP1_paper1_thesis/03_intergenic/intergenic_tables.duckdb  [optional]
#   outputs_elyP1_paper1_thesis/03_intergenic/03_intergenic_report.md
################################################################################

# -----------------------------------------------------------------------------
# 0. Project setup
# -----------------------------------------------------------------------------

setwd("~/Desktop/Ely")

message("\n============================================================")
message("Ely Paper 1 / Script 03: Define intergenic regions")
message("Working directory: ", getwd())
message("Started: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
message("============================================================\n")

t0 <- Sys.time()

required_pkgs <- c("data.table")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0L) {
  stop(
    "Missing required package(s): ", paste(missing_pkgs, collapse = ", "),
    "\nInstall with: install.packages(c(",
    paste(sprintf('"%s"', missing_pkgs), collapse = ", "), "))"
  )
}

suppressPackageStartupMessages({
  library(data.table)
})

OUT_ROOT <- file.path(getwd(), "outputs_elyP1_paper1_thesis")
OUT_DIR  <- file.path(OUT_ROOT, "03_intergenic")
FASTA_DIR <- file.path(OUT_DIR, "intergenic_sequences_by_genome")
LOG_DIR  <- file.path(OUT_ROOT, "logs")

for (d in c(OUT_ROOT, OUT_DIR, FASTA_DIR, LOG_DIR)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# Parallelization: by genome. Six genomes = safe and useful, but not overkill.
PARALLEL_CORES <- suppressWarnings(as.integer(Sys.getenv("ELYP1_CORES", unset = "6")))
if (is.na(PARALLEL_CORES) || PARALLEL_CORES < 1L) PARALLEL_CORES <- 1L
PARALLEL_CORES <- min(PARALLEL_CORES, parallel::detectCores(logical = TRUE), 6L)
BACKEND <- Sys.getenv("ELYP1_PARALLEL_BACKEND", unset = "auto")

# Intergenic length thresholds retained from the original thesis-era logic.
LENGTH_THRESHOLDS <- c(25L, 40L)

# Occupied features define boundaries for intergenic regions.
# Regulatory/mobile/misc features are deliberately NOT occupied here, because
# they may lie inside intergenic sequence and should be retained for later
# context annotation rather than removed from the intergenic opportunity space.
OCCUPIED_FEATURE_TYPES <- c("gene", "CDS", "tRNA", "rRNA", "ncRNA", "tmRNA", "misc_RNA")

# Feature priority for flanking annotation. CDS is preferred over gene when
# both occupy the same coordinates because CDS tends to carry product text.
FEATURE_PRIORITY <- data.table(
  feature_type = c("CDS", "tRNA", "rRNA", "ncRNA", "tmRNA", "misc_RNA", "gene"),
  feature_priority = c(1L, 2L, 2L, 2L, 2L, 2L, 5L)
)

# -----------------------------------------------------------------------------
# 1. Helpers
# -----------------------------------------------------------------------------

find_first_existing <- function(paths, label) {
  paths <- unique(paths[!is.na(paths) & nzchar(paths)])
  hit <- paths[file.exists(paths)]
  if (length(hit) == 0L) {
    stop(
      "Could not find ", label, ". Tried:\n  ",
      paste(paths, collapse = "\n  "),
      call. = FALSE
    )
  }
  normalizePath(hit[1], mustWork = TRUE)
}

safe_read_csv <- function(path, label) {
  message("Reading ", label, ": ", path)
  data.table::fread(path, showProgress = FALSE)
}

read_fasta_one <- function(path) {
  x <- readLines(path, warn = FALSE)
  if (length(x) == 0L) stop("FASTA file is empty: ", path)
  seq_lines <- x[!grepl("^>", x)]
  seq <- toupper(gsub("\\s+", "", paste(seq_lines, collapse = "")))
  seq <- chartr("U", "T", seq)
  seq
}

extract_circular_subseq <- function(seq, start, end, locus_bp, crosses_origin = FALSE) {
  start <- as.integer(start)
  end <- as.integer(end)
  locus_bp <- as.integer(locus_bp)
  if (is.na(start) || is.na(end) || is.na(locus_bp)) return(NA_character_)
  if (locus_bp <= 0L) return(NA_character_)

  if (!isTRUE(crosses_origin)) {
    if (start < 1L || end > locus_bp || start > end) return(NA_character_)
    return(substr(seq, start, end))
  }

  # Cross-origin region represented as start..locus_bp plus 1..end.
  if (start < 1L || start > locus_bp || end < 1L || end > locus_bp) return(NA_character_)
  paste0(substr(seq, start, locus_bp), substr(seq, 1L, end))
}

wrap_fasta_sequence <- function(s, width = 80L) {
  if (is.na(s) || !nzchar(s)) return("")
  starts <- seq(1L, nchar(s), by = width)
  paste(vapply(starts, function(i) substr(s, i, min(i + width - 1L, nchar(s))), character(1)), collapse = "\n")
}

write_fasta_dt <- function(dt, path, id_col = "intergenic_id", seq_col = "sequence", header_cols = NULL) {
  if (nrow(dt) == 0L) {
    writeLines(character(0), path)
    return(invisible(path))
  }
  con <- file(path, open = "wt")
  on.exit(close(con), add = TRUE)
  for (i in seq_len(nrow(dt))) {
    id <- as.character(dt[[id_col]][i])
    if (!is.null(header_cols)) {
      meta <- paste(vapply(header_cols, function(cc) paste0(cc, "=", as.character(dt[[cc]][i])), character(1)), collapse = "|")
      header <- paste0(">", id, "|", meta)
    } else {
      header <- paste0(">", id)
    }
    writeLines(header, con)
    writeLines(wrap_fasta_sequence(as.character(dt[[seq_col]][i])), con)
  }
  invisible(path)
}

merge_intervals <- function(dt) {
  empty <- data.table(
    merged_interval_order = integer(),
    occupied_start = integer(),
    occupied_end = integer(),
    occupied_width = integer()
  )
  if (is.null(dt) || nrow(dt) == 0L) return(empty)

  dt <- copy(dt)
  dt <- dt[!is.na(start) & !is.na(end) & start >= 1L & end >= start]
  if (nrow(dt) == 0L) return(empty)

  setorder(dt, start, end)

  starts <- integer(0)
  ends <- integer(0)
  current_start <- dt$start[1]
  current_end <- dt$end[1]

  if (nrow(dt) > 1L) {
    for (i in 2L:nrow(dt)) {
      s <- dt$start[i]
      e <- dt$end[i]
      if (s <= current_end + 1L) {
        current_end <- max(current_end, e)
      } else {
        starts <- c(starts, current_start)
        ends <- c(ends, current_end)
        current_start <- s
        current_end <- e
      }
    }
  }

  starts <- c(starts, current_start)
  ends <- c(ends, current_end)

  out <- data.table(
    merged_interval_order = seq_along(starts),
    occupied_start = as.integer(starts),
    occupied_end = as.integer(ends)
  )
  out[, occupied_width := occupied_end - occupied_start + 1L]
  out[]
}

define_intergenic_gaps <- function(merged, locus_bp, topology = "circular") {
  locus_bp <- as.integer(locus_bp)
  topology <- tolower(ifelse(is.na(topology), "", topology))
  is_circular <- grepl("circular", topology)

  empty <- data.table(
    intergenic_order = integer(),
    intergenic_start = integer(),
    intergenic_end = integer(),
    crosses_origin = logical(),
    intergenic_length_bp = integer(),
    gap_type = character()
  )

  if (is.na(locus_bp) || locus_bp <= 0L) return(empty)

  if (is.null(merged) || nrow(merged) == 0L) {
    return(data.table(
      intergenic_order = 1L,
      intergenic_start = 1L,
      intergenic_end = locus_bp,
      crosses_origin = FALSE,
      intergenic_length_bp = locus_bp,
      gap_type = "whole_genome_unoccupied"
    ))
  }

  setorder(merged, occupied_start, occupied_end)
  gaps <- list()
  k <- 0L

  if (is_circular) {
    # Between consecutive occupied intervals.
    if (nrow(merged) > 1L) {
      for (i in 1L:(nrow(merged) - 1L)) {
        gs <- merged$occupied_end[i] + 1L
        ge <- merged$occupied_start[i + 1L] - 1L
        if (gs <= ge) {
          k <- k + 1L
          gaps[[k]] <- data.table(
            intergenic_order = k,
            intergenic_start = gs,
            intergenic_end = ge,
            crosses_origin = FALSE,
            intergenic_length_bp = ge - gs + 1L,
            gap_type = "between_occupied_intervals"
          )
        }
      }
    }

    # Circular wraparound gap after last occupied interval and before first.
    wrap_start <- merged$occupied_end[nrow(merged)] + 1L
    wrap_end <- merged$occupied_start[1L] - 1L
    len_after_last <- if (wrap_start <= locus_bp) locus_bp - wrap_start + 1L else 0L
    len_before_first <- if (wrap_end >= 1L) wrap_end else 0L
    wrap_len <- len_after_last + len_before_first

    if (wrap_len > 0L) {
      k <- k + 1L
      if (len_after_last > 0L && len_before_first > 0L) {
        gaps[[k]] <- data.table(
          intergenic_order = k,
          intergenic_start = wrap_start,
          intergenic_end = wrap_end,
          crosses_origin = TRUE,
          intergenic_length_bp = wrap_len,
          gap_type = "circular_origin_spanning_gap"
        )
      } else if (len_after_last > 0L) {
        gaps[[k]] <- data.table(
          intergenic_order = k,
          intergenic_start = wrap_start,
          intergenic_end = locus_bp,
          crosses_origin = FALSE,
          intergenic_length_bp = wrap_len,
          gap_type = "terminal_gap_after_last_occupied"
        )
      } else {
        gaps[[k]] <- data.table(
          intergenic_order = k,
          intergenic_start = 1L,
          intergenic_end = wrap_end,
          crosses_origin = FALSE,
          intergenic_length_bp = wrap_len,
          gap_type = "terminal_gap_before_first_occupied"
        )
      }
    }
  } else {
    # Linear genome handling.
    if (merged$occupied_start[1L] > 1L) {
      k <- k + 1L
      gaps[[k]] <- data.table(
        intergenic_order = k,
        intergenic_start = 1L,
        intergenic_end = merged$occupied_start[1L] - 1L,
        crosses_origin = FALSE,
        intergenic_length_bp = merged$occupied_start[1L] - 1L,
        gap_type = "linear_prefix_gap"
      )
    }

    if (nrow(merged) > 1L) {
      for (i in 1L:(nrow(merged) - 1L)) {
        gs <- merged$occupied_end[i] + 1L
        ge <- merged$occupied_start[i + 1L] - 1L
        if (gs <= ge) {
          k <- k + 1L
          gaps[[k]] <- data.table(
            intergenic_order = k,
            intergenic_start = gs,
            intergenic_end = ge,
            crosses_origin = FALSE,
            intergenic_length_bp = ge - gs + 1L,
            gap_type = "between_occupied_intervals"
          )
        }
      }
    }

    if (merged$occupied_end[nrow(merged)] < locus_bp) {
      k <- k + 1L
      gaps[[k]] <- data.table(
        intergenic_order = k,
        intergenic_start = merged$occupied_end[nrow(merged)] + 1L,
        intergenic_end = locus_bp,
        crosses_origin = FALSE,
        intergenic_length_bp = locus_bp - merged$occupied_end[nrow(merged)],
        gap_type = "linear_suffix_gap"
      )
    }
  }

  if (length(gaps) == 0L) return(empty)
  out <- rbindlist(gaps, use.names = TRUE, fill = TRUE)
  out[, intergenic_order := seq_len(.N)]
  out[]
}

collapse_context_features <- function(features_g) {
  if (is.null(features_g) || nrow(features_g) == 0L) return(data.table())
  x <- copy(features_g)
  x <- x[feature_type %in% OCCUPIED_FEATURE_TYPES]
  x <- x[!is.na(feature_start_min) & !is.na(feature_end_max)]
  if (nrow(x) == 0L) return(data.table())
  x <- merge(x, FEATURE_PRIORITY, by = "feature_type", all.x = TRUE)
  x[is.na(feature_priority), feature_priority := 99L]
  x[, locus_tag_key := fifelse(!is.na(locus_tag) & nzchar(locus_tag), locus_tag, feature_id)]
  setorder(x, feature_start_min, feature_end_max, strand, locus_tag_key, feature_priority)

  # Keep best annotation row for each same interval/locus/strand.
  x <- x[, .SD[1L], by = .(feature_start_min, feature_end_max, strand, locus_tag_key)]
  setorder(x, feature_start_min, feature_end_max, feature_priority)
  x[]
}

pick_left_feature <- function(ctx, start, locus_bp, circular = TRUE) {
  if (nrow(ctx) == 0L) return(NULL)
  cand <- ctx[feature_end_max < start]
  if (nrow(cand) == 0L && isTRUE(circular)) cand <- ctx
  if (nrow(cand) == 0L) return(NULL)
  max_end <- max(cand$feature_end_max, na.rm = TRUE)
  cand <- cand[feature_end_max == max_end]
  setorder(cand, feature_priority, feature_start_min)
  cand[1L]
}

pick_right_feature <- function(ctx, end, locus_bp, circular = TRUE) {
  if (nrow(ctx) == 0L) return(NULL)
  cand <- ctx[feature_start_min > end]
  if (nrow(cand) == 0L && isTRUE(circular)) cand <- ctx
  if (nrow(cand) == 0L) return(NULL)
  min_start <- min(cand$feature_start_min, na.rm = TRUE)
  cand <- cand[feature_start_min == min_start]
  setorder(cand, feature_priority, feature_end_max)
  cand[1L]
}

orientation_classify <- function(left_strand, right_strand, crosses_origin = FALSE) {
  if (is.na(left_strand) || is.na(right_strand) || !nzchar(left_strand) || !nzchar(right_strand)) {
    return("unknown_or_terminal")
  }
  if (left_strand == "+" && right_strand == "-") return("convergent")
  if (left_strand == "-" && right_strand == "+") return("divergent")
  if (left_strand == right_strand) return("tandem_same_strand")
  "other_or_unknown"
}

add_flanking_context <- function(gaps, ctx, locus_bp, topology) {
  if (nrow(gaps) == 0L) return(gaps)
  is_circular <- grepl("circular", tolower(ifelse(is.na(topology), "", topology)))

  left_rows <- vector("list", nrow(gaps))
  right_rows <- vector("list", nrow(gaps))

  for (i in seq_len(nrow(gaps))) {
    left_rows[[i]] <- pick_left_feature(ctx, gaps$intergenic_start[i], locus_bp, circular = is_circular)
    right_rows[[i]] <- pick_right_feature(ctx, gaps$intergenic_end[i], locus_bp, circular = is_circular)
  }

  get_val <- function(row, col) {
    if (is.null(row) || nrow(row) == 0L || !(col %in% names(row))) return(NA_character_)
    as.character(row[[col]][1L])
  }
  get_int <- function(row, col) {
    if (is.null(row) || nrow(row) == 0L || !(col %in% names(row))) return(NA_integer_)
    as.integer(row[[col]][1L])
  }

  gaps[, upstream_feature_id := vapply(left_rows, get_val, character(1), col = "feature_id")]
  gaps[, upstream_feature_type := vapply(left_rows, get_val, character(1), col = "feature_type")]
  gaps[, upstream_locus_tag := vapply(left_rows, get_val, character(1), col = "locus_tag")]
  gaps[, upstream_gene := vapply(left_rows, get_val, character(1), col = "gene")]
  gaps[, upstream_product := vapply(left_rows, get_val, character(1), col = "product")]
  gaps[, upstream_strand := vapply(left_rows, get_val, character(1), col = "strand")]
  gaps[, upstream_end := vapply(left_rows, get_int, integer(1), col = "feature_end_max")]

  gaps[, downstream_feature_id := vapply(right_rows, get_val, character(1), col = "feature_id")]
  gaps[, downstream_feature_type := vapply(right_rows, get_val, character(1), col = "feature_type")]
  gaps[, downstream_locus_tag := vapply(right_rows, get_val, character(1), col = "locus_tag")]
  gaps[, downstream_gene := vapply(right_rows, get_val, character(1), col = "gene")]
  gaps[, downstream_product := vapply(right_rows, get_val, character(1), col = "product")]
  gaps[, downstream_strand := vapply(right_rows, get_val, character(1), col = "strand")]
  gaps[, downstream_start := vapply(right_rows, get_int, integer(1), col = "feature_start_min")]

  gaps[, orientation_class := mapply(
    orientation_classify,
    upstream_strand,
    downstream_strand,
    crosses_origin,
    USE.NAMES = FALSE
  )]

  gaps[]
}

find_fasta_for_genome <- function(genome_id, manifest = NULL) {
  # POTATO FIX:
  # Prefer genome-specific FASTA files in the working directory/raw folders before
  # trusting manifest paths. A stale or malformed manifest can otherwise point
  # multiple genomes to the same FASTA file, which creates sequence-length
  # mismatches downstream.
  local_candidates <- c(
    file.path(getwd(), paste0(genome_id, ".fasta")),
    file.path(getwd(), paste0(genome_id, ".fa")),
    file.path(getwd(), paste0(genome_id, ".fna")),
    file.path(getwd(), "data", "raw", "fasta", paste0(genome_id, ".fasta")),
    file.path(getwd(), "data", "raw", "fasta", paste0(genome_id, ".fa")),
    file.path(getwd(), "data", "raw", "fasta", paste0(genome_id, ".fna")),
    file.path(getwd(), "fasta", paste0(genome_id, ".fasta")),
    file.path(getwd(), "fasta", paste0(genome_id, ".fa")),
    file.path(getwd(), "fasta", paste0(genome_id, ".fna"))
  )

  manifest_candidates <- character(0)
  if (!is.null(manifest) && nrow(manifest) > 0L && "genome_id" %in% names(manifest)) {
    mf <- manifest[get("genome_id") == genome_id]
    possible_cols <- intersect(names(mf), c("fasta_path", "fasta_file", "fasta", "fasta_filename"))
    for (cc in possible_cols) {
      vals <- as.character(mf[[cc]])
      vals <- vals[!is.na(vals) & nzchar(vals)]
      manifest_candidates <- c(manifest_candidates, vals)
    }
  }

  # Keep local exact genome-id paths first; then manifest paths as fallback.
  candidates <- unique(c(local_candidates, manifest_candidates))
  candidates <- candidates[!is.na(candidates) & nzchar(candidates)]

  # Support relative manifest paths without duplicating absolute paths.
  relative_candidates <- candidates[!grepl("^(/|~|[A-Za-z]:)", candidates)]
  candidates <- unique(c(candidates, file.path(getwd(), relative_candidates)))

  hits <- candidates[file.exists(path.expand(candidates))]
  if (length(hits) == 0L) {
    stop("Could not find FASTA for genome ", genome_id, ". Tried: ", paste(candidates, collapse = "; "))
  }

  # Prefer exact basename match to avoid CB2/CB2A or stale manifest confusion.
  base_no_ext <- tools::file_path_sans_ext(basename(hits))
  exact <- hits[base_no_ext == genome_id]
  if (length(exact) > 0L) hits <- exact

  normalizePath(path.expand(hits[1L]), mustWork = TRUE)
}

run_parallel <- function(X, FUN, cores = 1L) {
  cores <- as.integer(cores)
  if (is.na(cores) || cores < 1L) cores <- 1L
  if (BACKEND == "serial" || cores <= 1L || .Platform$OS.type == "windows") {
    return(lapply(X, FUN))
  }
  parallel::mclapply(X, FUN, mc.cores = cores)
}

# -----------------------------------------------------------------------------
# 2. Locate and read inputs
# -----------------------------------------------------------------------------

parts_path <- find_first_existing(c(
  file.path(OUT_ROOT, "02_annotations", "genome_feature_parts_all.csv"),
  file.path(getwd(), "genome_feature_parts_all.csv"),
  file.path(getwd(), "02_annotations", "genome_feature_parts_all.csv")
), "genome_feature_parts_all.csv")

features_path <- find_first_existing(c(
  file.path(OUT_ROOT, "02_annotations", "genome_features_compact.csv"),
  file.path(OUT_ROOT, "02_annotations", "genome_features_all.csv"),
  file.path(getwd(), "genome_features_compact.csv"),
  file.path(getwd(), "genome_features_all.csv"),
  file.path(getwd(), "02_annotations", "genome_features_compact.csv"),
  file.path(getwd(), "02_annotations", "genome_features_all.csv")
), "genome_features_compact.csv or genome_features_all.csv")

manifest_path <- NA_character_
manifest_candidates <- c(
  file.path(OUT_ROOT, "01_genome_qc", "genome_manifest_validated.csv"),
  file.path(OUT_ROOT, "00_run_config", "genome_manifest.csv"),
  file.path(getwd(), "genome_manifest_validated.csv"),
  file.path(getwd(), "genome_manifest.csv")
)
manifest_hits <- manifest_candidates[file.exists(manifest_candidates)]
if (length(manifest_hits) > 0L) manifest_path <- normalizePath(manifest_hits[1L], mustWork = TRUE)

parts_all <- safe_read_csv(parts_path, "feature parts")
features_all <- safe_read_csv(features_path, "feature annotations")
manifest <- if (!is.na(manifest_path)) safe_read_csv(manifest_path, "genome manifest") else data.table()

# Defensive typing.
for (cc in c("part_start", "part_end", "part_width", "locus_bp", "feature_index", "part_order")) {
  if (cc %in% names(parts_all)) parts_all[, (cc) := as.integer(get(cc))]
}
for (cc in c("feature_start_min", "feature_end_max", "feature_width_sum", "locus_bp")) {
  if (cc %in% names(features_all)) features_all[, (cc) := as.integer(get(cc))]
}
if ("candidate_occupied_feature_for_intergenic_step" %in% names(parts_all)) {
  parts_all[, candidate_occupied_feature_for_intergenic_step := as.logical(candidate_occupied_feature_for_intergenic_step)]
} else {
  parts_all[, candidate_occupied_feature_for_intergenic_step := feature_type %in% OCCUPIED_FEATURE_TYPES]
}
if ("candidate_occupied_feature_for_intergenic_step" %in% names(features_all)) {
  features_all[, candidate_occupied_feature_for_intergenic_step := as.logical(candidate_occupied_feature_for_intergenic_step)]
} else {
  features_all[, candidate_occupied_feature_for_intergenic_step := feature_type %in% OCCUPIED_FEATURE_TYPES]
}

required_part_cols <- c("genome_id", "feature_id", "feature_type", "part_start", "part_end", "locus_bp", "topology")
missing_part_cols <- setdiff(required_part_cols, names(parts_all))
if (length(missing_part_cols) > 0L) {
  stop("Missing required columns in feature parts table: ", paste(missing_part_cols, collapse = ", "))
}

required_feature_cols <- c("genome_id", "feature_id", "feature_type", "feature_start_min", "feature_end_max", "strand")
missing_feature_cols <- setdiff(required_feature_cols, names(features_all))
if (length(missing_feature_cols) > 0L) {
  stop("Missing required columns in feature annotation table: ", paste(missing_feature_cols, collapse = ", "))
}

# -----------------------------------------------------------------------------
# 3. Per-genome intergenic definition
# -----------------------------------------------------------------------------

genome_table <- unique(parts_all[, .(genome_id, locus_bp, topology, accession)])
setorder(genome_table, genome_id)

genome_ids <- genome_table$genome_id
message("Genomes to process: ", paste(genome_ids, collapse = ", "))
message("Parallel cores requested/used: ", PARALLEL_CORES, "\n")

process_one_genome <- function(gid) {
  tryCatch({
    message("Defining intergenic regions for: ", gid)

    meta <- genome_table[genome_id == gid][1L]
    locus_bp <- as.integer(meta$locus_bp)
    topology <- as.character(meta$topology)
    accession <- as.character(meta$accession)

    # 3A. Occupied intervals.
    occ_parts <- parts_all[
      genome_id == gid &
        feature_type %in% OCCUPIED_FEATURE_TYPES &
        candidate_occupied_feature_for_intergenic_step == TRUE &
        !is.na(part_start) & !is.na(part_end)
    ]

    if (nrow(occ_parts) == 0L) {
      occupied_split <- data.table(start = integer(), end = integer())
    } else {
      occupied_split <- occ_parts[, .(
        start = as.integer(part_start),
        end = as.integer(part_end),
        part_crosses_origin = as.logical(ifelse("part_crosses_origin" %in% names(occ_parts), part_crosses_origin, FALSE))
      )]

      # Split any origin-crossing occupied interval into two linear pieces.
      normal <- occupied_split[is.na(part_crosses_origin) | part_crosses_origin == FALSE]
      crossing <- occupied_split[part_crosses_origin == TRUE]
      split_crossing <- data.table(start = integer(), end = integer())
      if (nrow(crossing) > 0L) {
        for (i in seq_len(nrow(crossing))) {
          split_crossing <- rbind(
            split_crossing,
            data.table(start = crossing$start[i], end = locus_bp),
            data.table(start = 1L, end = crossing$end[i]),
            use.names = TRUE,
            fill = TRUE
          )
        }
      }
      occupied_split <- rbind(
        normal[, .(start, end)],
        split_crossing,
        use.names = TRUE,
        fill = TRUE
      )
      occupied_split <- occupied_split[!is.na(start) & !is.na(end) & start >= 1L & end <= locus_bp & start <= end]
    }

    merged <- merge_intervals(occupied_split)
    if (nrow(merged) > 0L) {
      merged[, `:=`(
        genome_id = gid,
        accession = accession,
        locus_bp = locus_bp,
        topology = topology
      )]
      setcolorder(merged, c("genome_id", "accession", "locus_bp", "topology", "merged_interval_order", "occupied_start", "occupied_end", "occupied_width"))
    }

    # 3B. Complement = intergenic gaps.
    gaps <- define_intergenic_gaps(merged, locus_bp = locus_bp, topology = topology)
    if (nrow(gaps) > 0L) {
      gaps[, `:=`(
        genome_id = gid,
        accession = accession,
        locus_bp = locus_bp,
        topology = topology
      )]
      setorder(gaps, intergenic_start, intergenic_end)
      gaps[, intergenic_order := seq_len(.N)]
      gaps[, intergenic_id := sprintf("%s__IG%05d", gid, intergenic_order)]
    }

    # 3C. Add flanking gene/product context.
    ctx <- collapse_context_features(features_all[genome_id == gid])
    if (nrow(gaps) > 0L) gaps <- add_flanking_context(gaps, ctx, locus_bp = locus_bp, topology = topology)

    # 3D. Extract positive-strand intergenic sequences for BLAST input.
    fasta_path <- find_fasta_for_genome(gid, manifest)
    genome_seq <- read_fasta_one(fasta_path)
    fasta_total_bp <- nchar(genome_seq)

    if (fasta_total_bp != locus_bp) {
      warning("FASTA length differs from GenBank locus length for ", gid, ": FASTA=", fasta_total_bp, "; GBK=", locus_bp)
    }

    if (nrow(gaps) > 0L) {
      gaps[, sequence := mapply(
        extract_circular_subseq,
        seq = genome_seq,
        start = intergenic_start,
        end = intergenic_end,
        locus_bp = locus_bp,
        crosses_origin = crosses_origin,
        USE.NAMES = FALSE
      )]
      gaps[, sequence_length_bp := nchar(sequence)]
      gaps[, sequence_length_matches_coordinate_length := sequence_length_bp == intergenic_length_bp]
      gaps[, gc_fraction := {
        s <- sequence
        n_gc <- gregexpr("[GC]", s, perl = TRUE)
        vapply(seq_along(s), function(ii) {
          if (is.na(s[ii]) || !nzchar(s[ii])) return(NA_real_)
          hits <- n_gc[[ii]]
          gc_n <- if (length(hits) == 1L && hits[1L] == -1L) 0L else length(hits)
          gc_n / nchar(s[ii])
        }, numeric(1))
      }]
      gaps[, n_non_acgtn := nchar(gsub("[ACGTN]", "", sequence))]
      gaps[, length_gt_25 := intergenic_length_bp > 25L]
      gaps[, length_gt_40 := intergenic_length_bp > 40L]
      gaps[, length_ge_25 := intergenic_length_bp >= 25L]
      gaps[, length_ge_40 := intergenic_length_bp >= 40L]
    }

    # 3E. Per-genome FASTA.
    if (nrow(gaps) > 0L) {
      fasta_out <- file.path(FASTA_DIR, paste0(gid, "_intergenic_sequences.fasta"))
      write_fasta_dt(
        gaps,
        fasta_out,
        id_col = "intergenic_id",
        seq_col = "sequence",
        header_cols = c("genome_id", "intergenic_start", "intergenic_end", "intergenic_length_bp", "crosses_origin", "orientation_class")
      )
    } else {
      fasta_out <- file.path(FASTA_DIR, paste0(gid, "_intergenic_sequences.fasta"))
      writeLines(character(0), fasta_out)
    }

    qc <- data.table(
      genome_id = gid,
      accession = accession,
      locus_bp = locus_bp,
      topology = topology,
      fasta_path = fasta_path,
      fasta_total_bp = fasta_total_bp,
      n_occupied_parts_raw = nrow(occ_parts),
      n_occupied_intervals_merged = nrow(merged),
      occupied_bp_merged = if (nrow(merged) > 0L) sum(merged$occupied_width) else 0L,
      n_intergenic_regions = nrow(gaps),
      intergenic_bp_total = if (nrow(gaps) > 0L) sum(gaps$intergenic_length_bp) else 0L,
      n_sequence_length_mismatches = if (nrow(gaps) > 0L) sum(!gaps$sequence_length_matches_coordinate_length, na.rm = TRUE) else 0L,
      n_intergenic_with_non_acgtn = if (nrow(gaps) > 0L) sum(gaps$n_non_acgtn > 0L, na.rm = TRUE) else 0L,
      parse_status = "PASS",
      error_message = NA_character_
    )
    qc[, intergenic_fraction_of_genome := intergenic_bp_total / locus_bp]
    qc[, occupied_fraction_of_genome := occupied_bp_merged / locus_bp]

    list(
      genome_id = gid,
      gaps = gaps,
      merged = merged,
      qc = qc,
      error = data.table(
        genome_id = gid,
        error_stage = NA_character_,
        error_message = NA_character_
      )[0]
    )
  }, error = function(e) {
    list(
      genome_id = gid,
      gaps = data.table(),
      merged = data.table(),
      qc = data.table(
        genome_id = gid,
        accession = NA_character_,
        locus_bp = NA_integer_,
        topology = NA_character_,
        fasta_path = NA_character_,
        fasta_total_bp = NA_integer_,
        n_occupied_parts_raw = NA_integer_,
        n_occupied_intervals_merged = NA_integer_,
        occupied_bp_merged = NA_integer_,
        n_intergenic_regions = NA_integer_,
        intergenic_bp_total = NA_integer_,
        n_sequence_length_mismatches = NA_integer_,
        n_intergenic_with_non_acgtn = NA_integer_,
        parse_status = "FAIL",
        error_message = conditionMessage(e),
        intergenic_fraction_of_genome = NA_real_,
        occupied_fraction_of_genome = NA_real_
      ),
      error = data.table(
        genome_id = gid,
        error_stage = "process_one_genome",
        error_message = conditionMessage(e)
      )
    )
  })
}

results <- run_parallel(as.list(genome_ids), process_one_genome, cores = PARALLEL_CORES)

intergenic_all <- rbindlist(lapply(results, `[[`, "gaps"), use.names = TRUE, fill = TRUE)
occupied_merged_all <- rbindlist(lapply(results, `[[`, "merged"), use.names = TRUE, fill = TRUE)
qc_summary <- rbindlist(lapply(results, `[[`, "qc"), use.names = TRUE, fill = TRUE)
error_summary <- rbindlist(lapply(results, `[[`, "error"), use.names = TRUE, fill = TRUE)

if (nrow(error_summary) == 0L) {
  error_summary <- data.table(genome_id = character(), error_stage = character(), error_message = character())
}

# -----------------------------------------------------------------------------
# 4. Summary tables
# -----------------------------------------------------------------------------

if (nrow(intergenic_all) > 0L) {
  setorder(intergenic_all, genome_id, intergenic_order)

  # Friendly coordinate label for downstream BLAST/table use.
  intergenic_all[, coordinate_label := fifelse(
    crosses_origin,
    paste0(intergenic_start, "..", locus_bp, "+1..", intergenic_end),
    paste0(intergenic_start, "..", intergenic_end)
  )]

  # data.table is strict about grouped-result column types. Force every
  # count-like field to integer and every bp/statistic field to numeric so that
  # genomes with odd/even medians or empty edge cases cannot produce integer vs
  # double mismatches across groups.
  intergenic_summary_by_genome <- intergenic_all[, .(
    n_intergenic_regions = as.integer(.N),
    intergenic_bp_total = as.numeric(sum(as.numeric(intergenic_length_bp), na.rm = TRUE)),
    intergenic_bp_mean = as.numeric(mean(as.numeric(intergenic_length_bp), na.rm = TRUE)),
    intergenic_bp_median = as.numeric(median(as.numeric(intergenic_length_bp), na.rm = TRUE)),
    intergenic_bp_min = as.numeric(min(as.numeric(intergenic_length_bp), na.rm = TRUE)),
    intergenic_bp_max = as.numeric(max(as.numeric(intergenic_length_bp), na.rm = TRUE)),
    n_intergenic_gt_25bp = as.integer(sum(length_gt_25, na.rm = TRUE)),
    n_intergenic_gt_40bp = as.integer(sum(length_gt_40, na.rm = TRUE)),
    n_origin_spanning_intergenic = as.integer(sum(crosses_origin, na.rm = TRUE)),
    n_sequence_length_mismatches = as.integer(sum(!sequence_length_matches_coordinate_length, na.rm = TRUE)),
    n_intergenic_with_non_acgtn = as.integer(sum(n_non_acgtn > 0L, na.rm = TRUE)),
    locus_bp = as.numeric(unique(locus_bp)[1])
  ), by = genome_id]
  intergenic_summary_by_genome[, intergenic_fraction_of_genome := as.numeric(intergenic_bp_total) / as.numeric(locus_bp)]

  threshold_summary <- rbindlist(lapply(LENGTH_THRESHOLDS, function(th) {
    intergenic_all[, .(
      threshold_bp = as.integer(th),
      n_intergenic_above_threshold = as.integer(sum(intergenic_length_bp > th, na.rm = TRUE)),
      pct_intergenic_above_threshold = as.numeric(mean(intergenic_length_bp > th, na.rm = TRUE)),
      bp_above_threshold_total = as.numeric(sum(as.numeric(intergenic_length_bp[intergenic_length_bp > th]), na.rm = TRUE))
    ), by = genome_id]
  }), use.names = TRUE, fill = TRUE)

  compact_drop <- intersect(names(intergenic_all), c("sequence"))
  intergenic_compact <- copy(intergenic_all)
  if (length(compact_drop) > 0L) intergenic_compact[, (compact_drop) := NULL]
} else {
  intergenic_summary_by_genome <- data.table()
  threshold_summary <- data.table()
  intergenic_compact <- data.table()
}

occupied_summary_by_genome <- if (nrow(occupied_merged_all) > 0L) {
  occupied_merged_all[, .(
    n_occupied_intervals_merged = as.integer(.N),
    occupied_bp_merged = as.numeric(sum(as.numeric(occupied_width), na.rm = TRUE)),
    occupied_interval_bp_mean = as.numeric(mean(as.numeric(occupied_width), na.rm = TRUE)),
    occupied_interval_bp_median = as.numeric(median(as.numeric(occupied_width), na.rm = TRUE)),
    occupied_interval_bp_min = as.numeric(min(as.numeric(occupied_width), na.rm = TRUE)),
    occupied_interval_bp_max = as.numeric(max(as.numeric(occupied_width), na.rm = TRUE)),
    locus_bp = as.numeric(unique(locus_bp)[1])
  ), by = genome_id][, occupied_fraction_of_genome := as.numeric(occupied_bp_merged) / as.numeric(locus_bp)][]
} else {
  data.table()
}

# -----------------------------------------------------------------------------
# 5. Write outputs
# -----------------------------------------------------------------------------

message("\nWriting Script 03 outputs to: ", OUT_DIR)

fwrite(intergenic_all, file.path(OUT_DIR, "intergenic_regions_all.csv"))
fwrite(intergenic_compact, file.path(OUT_DIR, "intergenic_regions_compact.csv"))
fwrite(occupied_merged_all, file.path(OUT_DIR, "occupied_intervals_merged_all.csv"))
fwrite(intergenic_summary_by_genome, file.path(OUT_DIR, "intergenic_summary_by_genome.csv"))
fwrite(occupied_summary_by_genome, file.path(OUT_DIR, "occupied_interval_summary_by_genome.csv"))
fwrite(threshold_summary, file.path(OUT_DIR, "intergenic_length_threshold_summary.csv"))
fwrite(qc_summary, file.path(OUT_DIR, "intergenic_qc_summary.csv"))
fwrite(error_summary, file.path(OUT_DIR, "intergenic_definition_errors.csv"))

# All-genome FASTA for Script 04 self-BLAST.
if (nrow(intergenic_all) > 0L) {
  write_fasta_dt(
    intergenic_all,
    file.path(OUT_DIR, "intergenic_sequences_all.fasta"),
    id_col = "intergenic_id",
    seq_col = "sequence",
    header_cols = c("genome_id", "intergenic_start", "intergenic_end", "intergenic_length_bp", "crosses_origin", "orientation_class")
  )
} else {
  writeLines(character(0), file.path(OUT_DIR, "intergenic_sequences_all.fasta"))
}

# Optional DuckDB tables for fast querying downstream.
duckdb_written <- FALSE
if (requireNamespace("duckdb", quietly = TRUE) && requireNamespace("DBI", quietly = TRUE)) {
  db_path <- file.path(OUT_DIR, "intergenic_tables.duckdb")
  if (file.exists(db_path)) file.remove(db_path)
  con <- DBI::dbConnect(duckdb::duckdb(), dbdir = db_path)
  on.exit(try(DBI::dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)

  DBI::dbWriteTable(con, "intergenic_regions_all", intergenic_all, overwrite = TRUE)
  DBI::dbWriteTable(con, "intergenic_regions_compact", intergenic_compact, overwrite = TRUE)
  DBI::dbWriteTable(con, "occupied_intervals_merged_all", occupied_merged_all, overwrite = TRUE)
  DBI::dbWriteTable(con, "intergenic_summary_by_genome", intergenic_summary_by_genome, overwrite = TRUE)
  DBI::dbWriteTable(con, "intergenic_qc_summary", qc_summary, overwrite = TRUE)
  duckdb_written <- TRUE
}

# RDS bundle for debugging/reuse.
saveRDS(
  list(
    intergenic_all = intergenic_all,
    intergenic_compact = intergenic_compact,
    occupied_merged_all = occupied_merged_all,
    intergenic_summary_by_genome = intergenic_summary_by_genome,
    occupied_summary_by_genome = occupied_summary_by_genome,
    threshold_summary = threshold_summary,
    qc_summary = qc_summary,
    errors = error_summary,
    script = "03_elyP1_define_intergenic_regions.R",
    timestamp = Sys.time()
  ),
  file.path(OUT_DIR, "elyP1_script03_intergenic_bundle.rds")
)

# -----------------------------------------------------------------------------
# 6. Markdown report
# -----------------------------------------------------------------------------

elapsed <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 2)
all_pass <- nrow(qc_summary) > 0L && all(qc_summary$parse_status == "PASS") &&
  all(qc_summary$n_sequence_length_mismatches == 0L, na.rm = TRUE)

report_path <- file.path(OUT_DIR, "03_intergenic_report.md")
report_lines <- c(
  "# Ely Paper 1 Script 03: Intergenic Region Definition Report",
  "",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("Working directory: `", getwd(), "`"),
  paste0("Elapsed seconds: ", elapsed),
  paste0("Parallel cores used: ", PARALLEL_CORES),
  paste0("DuckDB written: ", duckdb_written),
  "",
  "## Potato-mode boundary",
  "",
  "This script defines the full intergenic opportunity space. It does not define repeats, hairpins, function, or phage-host causality. Repeats should be defined in Script 04 by self-BLAST of these intergenic sequences.",
  "",
  "## Inputs",
  "",
  paste0("- Feature parts: `", parts_path, "`"),
  paste0("- Feature annotations: `", features_path, "`"),
  paste0("- Genome manifest: `", ifelse(is.na(manifest_path), "not found; FASTA paths inferred", manifest_path), "`"),
  "",
  "## QC verdict",
  "",
  paste0("- All genomes passed Script 03 QC: ", all_pass),
  paste0("- Number of genomes processed: ", nrow(qc_summary)),
  paste0("- Total intergenic regions: ", ifelse(nrow(intergenic_all) > 0L, nrow(intergenic_all), 0L)),
  paste0("- Total intergenic bp: ", ifelse(nrow(intergenic_all) > 0L, sum(intergenic_all$intergenic_length_bp, na.rm = TRUE), 0L)),
  paste0("- Sequence length mismatches: ", ifelse(nrow(qc_summary) > 0L, sum(qc_summary$n_sequence_length_mismatches, na.rm = TRUE), NA_integer_)),
  "",
  "## Main outputs",
  "",
  "- `intergenic_regions_all.csv`",
  "- `intergenic_regions_compact.csv`",
  "- `intergenic_sequences_all.fasta`",
  "- `intergenic_sequences_by_genome/`",
  "- `intergenic_summary_by_genome.csv`",
  "- `intergenic_length_threshold_summary.csv`",
  "- `intergenic_qc_summary.csv`",
  "",
  "## Next script",
  "",
  "`04_elyP1_self_blast_intergenic_repeats.R` should use `intergenic_sequences_all.fasta` to identify BLAST-supported recurrent intergenic repeat candidates."
)
writeLines(report_lines, report_path)

# -----------------------------------------------------------------------------
# 7. Console summary
# -----------------------------------------------------------------------------

message("\n================ Script 03 summary ================")
print(qc_summary[, .(
  genome_id,
  locus_bp,
  n_occupied_intervals_merged,
  occupied_bp_merged,
  n_intergenic_regions,
  intergenic_bp_total,
  intergenic_fraction_of_genome,
  n_sequence_length_mismatches,
  parse_status
)])

if (nrow(intergenic_summary_by_genome) > 0L) {
  message("\nIntergenic length summary:")
  print(intergenic_summary_by_genome[, .(
    genome_id,
    n_intergenic_regions,
    intergenic_bp_median,
    intergenic_bp_max,
    n_intergenic_gt_25bp,
    n_intergenic_gt_40bp
  )])
}

if (nrow(error_summary) > 0L) {
  message("\nErrors were recorded. See: ", file.path(OUT_DIR, "intergenic_definition_errors.csv"))
  print(error_summary)
}

message("\nReport written: ", report_path)
message("Finished: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
message("Elapsed seconds: ", elapsed)
message("===================================================\n")

