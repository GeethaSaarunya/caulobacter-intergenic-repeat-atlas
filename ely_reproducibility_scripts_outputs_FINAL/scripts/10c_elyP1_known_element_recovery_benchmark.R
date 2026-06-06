# ==============================================================================
# Ely Paper 1 / Caulobacter repeat atlas
# Script 10C: recovery benchmark against known Caulobacter noncoding annotations
# ------------------------------------------------------------------------------
# Reviewer potato addressed:
#   "The atlas is never tested for its ability to recover known Caulobacter
#    intergenic elements such as sRNAs/ncRNAs, cell-cycle TSSs, GANTC sites,
#    or Rfam annotations."
#
# What this script does with real data only:
#   1. Reads atlas candidate coordinates from Script 09 or Script 08B.
#   2. Reads external known-element annotation files supplied by the author.
#   3. Automatically derives GANTC motif coordinates from available FASTA files.
#   4. Intersects known elements with candidate windows using coordinate overlap
#      and distance-to-candidate rules.
#   5. Reports recovery by annotation class and atlas tier.
#
# Required author-supplied external files for full benchmark:
#   Place CSV/TSV/BED files in:
#     data/external/caulobacter_known_annotations/
#   Accepted columns are flexible, but should include genome_id or accession and
#   start/end coordinates. Optional columns: strand, annotation_class, source,
#   element_id, name.
# ==============================================================================
suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) stop("Install data.table")
})
library(data.table)

SCRIPT_NAME <- "10c_elyP1_known_element_recovery_benchmark.R"
RUN_STARTED <- Sys.time()
PROJECT_DIR <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
OUTPUT_ROOT <- file.path(PROJECT_DIR, "outputs_elyP1_paper1_thesis")
OUT_DIR <- file.path(OUTPUT_ROOT, "10c_known_element_recovery_benchmark")
TABLE_DIR <- file.path(OUT_DIR, "tables")
REPORT_DIR <- file.path(OUT_DIR, "reports")
for (d in c(OUT_DIR, TABLE_DIR, REPORT_DIR)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

EXT_DIR <- file.path(PROJECT_DIR, "data", "external", "caulobacter_known_annotations")
dir.create(EXT_DIR, recursive = TRUE, showWarnings = FALSE)

find_file <- function(filename, roots = c(OUTPUT_ROOT, PROJECT_DIR, "/mnt/data")) {
  hits <- unique(c(file.path(roots, filename), list.files(roots, pattern = paste0("^", basename(filename), "$"), recursive = TRUE, full.names = TRUE)))
  hits <- hits[file.exists(hits)]
  if (!length(hits)) return(NA_character_)
  normalizePath(hits[[1]], winslash = "/", mustWork = TRUE)
}
write_table <- function(dt, filename) data.table::fwrite(dt, file.path(TABLE_DIR, filename))
num <- function(x) suppressWarnings(as.numeric(x))

pick_col <- function(dt, candidates, required = TRUE, label = "column") {
  hit <- intersect(candidates, names(dt))
  if (length(hit)) return(hit[[1]])
  if (required) stop("Could not find required ", label, ". Tried: ", paste(candidates, collapse = ", "))
  NA_character_
}

standardize_intervals <- function(dt, source_file = NA_character_, default_class = NA_character_) {
  dt <- as.data.table(dt)
  if (!nrow(dt)) return(data.table())
  # BED files often come as V1/V2/V3 with 0-based start. We convert start+1 only if detected as BED.
  genome_col <- pick_col(dt, c("genome_id", "genome", "strain", "accession", "seqid", "chrom", "chromosome", "V1"), TRUE, "genome/seqid")
  start_col <- pick_col(dt, c("start", "start_bp", "genomic_start", "left", "V2"), TRUE, "start")
  end_col <- pick_col(dt, c("end", "end_bp", "genomic_end", "right", "stop", "V3"), TRUE, "end")
  strand_col <- pick_col(dt, c("strand", "orientation", "V6"), FALSE)
  class_col <- pick_col(dt, c("annotation_class", "class", "type", "feature_type", "source_class"), FALSE)
  id_col <- pick_col(dt, c("element_id", "known_element_id", "id", "name", "gene", "locus_tag", "V4"), FALSE)
  source_col <- pick_col(dt, c("source", "dataset", "reference"), FALSE)
  out <- data.table(
    known_element_id = if (!is.na(id_col)) as.character(dt[[id_col]]) else paste0("known_", seq_len(nrow(dt))),
    genome_id = as.character(dt[[genome_col]]),
    known_start = num(dt[[start_col]]),
    known_end = num(dt[[end_col]]),
    strand = if (!is.na(strand_col)) as.character(dt[[strand_col]]) else NA_character_,
    annotation_class = if (!is.na(class_col)) as.character(dt[[class_col]]) else default_class,
    source = if (!is.na(source_col)) as.character(dt[[source_col]]) else basename(source_file),
    source_file = basename(source_file)
  )
  # If start is 0 and end > start as BED, convert start to 1-based. Use conservative detection only for .bed.
  if (grepl("\\.bed$", source_file, ignore.case = TRUE) && any(out$known_start == 0, na.rm = TRUE)) {
    out[, known_start := known_start + 1]
  }
  out[, known_start := as.integer(pmin(known_start, known_end, na.rm = TRUE))]
  out[, known_end := as.integer(pmax(known_start, known_end, na.rm = TRUE))]
  out <- out[!is.na(genome_id) & !is.na(known_start) & !is.na(known_end)]
  out
}

read_reference_file <- function(path) {
  if (grepl("\\.bed$", path, ignore.case = TRUE)) {
    dt <- fread(path, header = FALSE, sep = "\t", fill = TRUE, showProgress = FALSE)
  } else {
    dt <- fread(path, fill = TRUE, showProgress = FALSE)
  }
  cls <- tools::file_path_sans_ext(basename(path))
  standardize_intervals(dt, path, default_class = cls)
}

read_fasta_simple <- function(path) {
  x <- readLines(path, warn = FALSE)
  headers <- grep("^>", x)
  if (!length(headers)) return(data.table())
  starts <- headers + 1L
  ends <- c(headers[-1] - 1L, length(x))
  rbindlist(lapply(seq_along(headers), function(i) {
    id <- sub("^>", "", x[headers[i]])
    id <- strsplit(id, "\\s+")[[1]][1]
    seq <- paste(x[starts[i]:ends[i]], collapse = "")
    data.table(fasta_id = id, sequence = toupper(gsub("[^ACGTN]", "N", seq)))
  }))
}

derive_gantc_sites <- function() {
  fasta_candidates <- c(
    list.files(file.path(PROJECT_DIR, "data", "raw", "fasta"), pattern = "\\.(fa|fna|fasta)$", full.names = TRUE, ignore.case = TRUE),
    list.files(PROJECT_DIR, pattern = "\\.(fa|fna|fasta)$", full.names = TRUE, ignore.case = TRUE)
  )
  fasta_candidates <- unique(fasta_candidates[file.exists(fasta_candidates)])
  if (!length(fasta_candidates)) return(data.table())
  all_sites <- list()
  k <- 0L
  for (fp in fasta_candidates) {
    genome_guess <- tools::file_path_sans_ext(basename(fp))
    fa <- read_fasta_simple(fp)
    if (!nrow(fa)) next
    for (i in seq_len(nrow(fa))) {
      s <- fa$sequence[i]
      # GANTC where N can be any base: GA[ACGT]TC
      locs <- gregexpr("GA[ACGT]TC", s, perl = TRUE)[[1]]
      locs <- locs[locs > 0]
      if (length(locs)) {
        k <- k + 1L
        all_sites[[k]] <- data.table(
          known_element_id = paste0(genome_guess, "_GANTC_", seq_along(locs)),
          genome_id = genome_guess,
          known_start = as.integer(locs),
          known_end = as.integer(locs + 4L),
          strand = "+",
          annotation_class = "GANTC_motif_derived_from_FASTA",
          source = "derived_from_FASTA",
          source_file = basename(fp)
        )
      }
    }
  }
  rbindlist(all_sites, fill = TRUE)
}

# ---- Candidate atlas coordinates --------------------------------------------
# Prefer final Script 09, but fall back to Script 08B candidate table.
candidate_path <- find_file(file.path("09_structure_context_prioritization", "tables", "candidate_structure_context_prioritization_all.csv"))
if (is.na(candidate_path)) candidate_path <- find_file(file.path("08b_context_proximity_narrowing", "tables", "candidate_hairpin_position_proximity_bands.csv"))
if (is.na(candidate_path)) stop("Cannot find Script 09 or 08B candidate-level table. Run Scripts 08B-09 first.")
cand <- fread(candidate_path, showProgress = FALSE)
for (cc in c("repeat_candidate_id", "genome_id", "intergenic_id")) if (!cc %in% names(cand)) stop("Candidate table missing: ", cc)

# Need genomic start/end for candidate or hairpin window. Use hairpin genomic approximations if available, otherwise intergenic start/end.
if (all(c("hairpin_genomic_start_approx", "hairpin_genomic_end_approx") %in% names(cand))) {
  cand[, candidate_start := num(hairpin_genomic_start_approx)]
  cand[, candidate_end := num(hairpin_genomic_end_approx)]
} else if (all(c("start", "end") %in% names(cand))) {
  cand[, candidate_start := num(start)]
  cand[, candidate_end := num(end)]
} else if (all(c("intergenic_start", "intergenic_end") %in% names(cand))) {
  cand[, candidate_start := num(intergenic_start)]
  cand[, candidate_end := num(intergenic_end)]
} else if (all(c("start_bp", "end_bp") %in% names(cand))) {
  cand[, candidate_start := num(start_bp)]
  cand[, candidate_end := num(end_bp)]
} else {
  # Try joining Script03 intergenic coordinates.
  intergenic_path <- find_file(file.path("03_intergenic", "intergenic_regions_all.csv"))
  if (is.na(intergenic_path)) stop("Candidate table lacks coordinates and Script03 intergenic table was not found.")
  ig <- fread(intergenic_path, showProgress = FALSE)
  start_col <- pick_col(ig, c("intergenic_start", "start", "start_bp", "left"), TRUE, "intergenic start")
  end_col <- pick_col(ig, c("intergenic_end", "end", "end_bp", "right"), TRUE, "intergenic end")
  ig2 <- ig[, .(genome_id, intergenic_id, intergenic_start_join = num(get(start_col)), intergenic_end_join = num(get(end_col)))]
  cand <- merge(cand, ig2, by = c("genome_id", "intergenic_id"), all.x = TRUE)
  cand[, candidate_start := intergenic_start_join]
  cand[, candidate_end := intergenic_end_join]
}
cand[, candidate_start := as.integer(pmin(candidate_start, candidate_end, na.rm = TRUE))]
cand[, candidate_end := as.integer(pmax(candidate_start, candidate_end, na.rm = TRUE))]
cand <- cand[!is.na(candidate_start) & !is.na(candidate_end)]
if (!nrow(cand)) stop("No candidates with usable genomic coordinates.")

# Standardize tier/class columns.
if (!"structure_context_tier" %in% names(cand)) cand[, structure_context_tier := NA_character_]
if (!"candidate_priority_tier" %in% names(cand)) cand[, candidate_priority_tier := NA_character_]
if (!"candidate_structure_context_class" %in% names(cand)) cand[, candidate_structure_context_class := NA_character_]
write_table(cand, "candidate_coordinates_used_for_recovery.csv")

# ---- External known annotations ---------------------------------------------
ref_files <- list.files(EXT_DIR, pattern = "\\.(csv|tsv|txt|bed)$", full.names = TRUE, ignore.case = TRUE)
known_list <- lapply(ref_files, function(fp) {
  tryCatch(read_reference_file(fp), error = function(e) {
    warning("Could not parse reference file: ", fp, " | ", conditionMessage(e))
    data.table()
  })
})
known_external <- rbindlist(known_list, fill = TRUE)
known_gantc <- derive_gantc_sites()
known <- rbindlist(list(known_external, known_gantc), fill = TRUE)
known[, known_element_id := ifelse(is.na(known_element_id) | !nzchar(known_element_id), paste0("known_", .I), known_element_id)]
known[, annotation_class := ifelse(is.na(annotation_class) | !nzchar(annotation_class), "unspecified_known_annotation", annotation_class)]
write_table(known, "known_annotation_catalog_standardized.csv")

if (!nrow(known)) {
  template <- data.table(
    element_id = c("example_sRNA_001", "example_TSS_001"),
    genome_id = c("NA1000", "NA1000"),
    start = c(1000, 2500),
    end = c(1100, 2500),
    strand = c("+", "+"),
    annotation_class = c("published_sRNA", "published_TSS"),
    source = c("Schrader_2014_placeholder_filename", "Zhou_2015_placeholder_filename")
  )
  fwrite(template, file.path(EXT_DIR, "REFERENCE_FILE_TEMPLATE_do_not_analyze.csv"))
  stop("No known annotation files or FASTA-derived GANTC sites were found. Place real reference files in data/external/caulobacter_known_annotations/. A template was written there.")
}

# ---- Coordinate overlap and distance recovery --------------------------------
# Simpler distance-based recovery, works for points and intervals.
setkey(cand, genome_id)
setkey(known, genome_id)
pairs <- cand[known, allow.cartesian = TRUE, nomatch = 0L]
pairs[, distance_bp := fifelse(candidate_end < known_start, known_start - candidate_end,
                               fifelse(candidate_start > known_end, candidate_start - known_end, 0))]
thresholds <- c(0L, 50L, 100L, 250L, 500L)
for (w in thresholds) pairs[, paste0("recovered_within_", w, "bp") := distance_bp <= w]
write_table(pairs, "candidate_known_annotation_pairwise_distances.csv")

# Known-element recovery sensitivity.
known_recovery <- rbindlist(lapply(thresholds, function(w) {
  flag <- paste0("recovered_within_", w, "bp")
  rec <- pairs[get(flag) == TRUE, .(
    n_recovered_known_elements = uniqueN(known_element_id),
    n_candidate_hits = uniqueN(repeat_candidate_id),
    median_distance_bp = median(distance_bp, na.rm = TRUE)
  ), by = .(annotation_class)]
  denom <- known[, .(n_known_elements = uniqueN(known_element_id)), by = annotation_class]
  out <- merge(denom, rec, by = "annotation_class", all.x = TRUE)
  for (cc in c("n_recovered_known_elements", "n_candidate_hits")) out[is.na(get(cc)), (cc) := 0L]
  out[, recovery_window_bp := w]
  out[, recovery_fraction := n_recovered_known_elements / pmax(n_known_elements, 1)]
  out
}), fill = TRUE)
setcolorder(known_recovery, c("recovery_window_bp", "annotation_class"))
write_table(known_recovery, "known_element_recovery_by_class_and_window.csv")

# Candidate-tier recovery: among atlas candidates, what fraction is near known annotations?
tier_cols <- intersect(c("structure_context_tier", "candidate_priority_tier", "candidate_structure_context_class"), names(cand))
candidate_recovery <- rbindlist(lapply(thresholds, function(w) {
  flag <- paste0("recovered_within_", w, "bp")
  hit_ids <- unique(pairs[get(flag) == TRUE, repeat_candidate_id])
  tmp <- copy(cand)
  tmp[, has_known_annotation_hit := repeat_candidate_id %in% hit_ids]
  if (length(tier_cols)) {
    tmp[, .(
      n_candidates = .N,
      n_candidates_with_known_hit = sum(has_known_annotation_hit),
      fraction_with_known_hit = mean(has_known_annotation_hit)
    ), by = tier_cols][, recovery_window_bp := w]
  } else {
    tmp[, .(
      n_candidates = .N,
      n_candidates_with_known_hit = sum(has_known_annotation_hit),
      fraction_with_known_hit = mean(has_known_annotation_hit)
    )][, recovery_window_bp := w]
  }
}), fill = TRUE)
write_table(candidate_recovery, "candidate_tier_known_annotation_hit_summary.csv")

run_config <- data.table(
  parameter = c("script", "run_started", "project_dir", "candidate_table", "external_reference_dir", "n_external_reference_files", "n_known_annotations_total", "n_gantc_sites_derived"),
  value = as.character(c(SCRIPT_NAME, RUN_STARTED, PROJECT_DIR, candidate_path, EXT_DIR, length(ref_files), nrow(known), nrow(known_gantc)))
)
write_table(run_config, "10c_run_config.csv")

report_lines <- c(
  "# Script 10C known-element recovery report",
  "",
  paste0("Generated: ", Sys.time()),
  paste0("Candidate table: `", candidate_path, "`"),
  paste0("External reference directory: `", EXT_DIR, "`"),
  paste0("External reference files detected: ", length(ref_files)),
  paste0("Total known annotations analyzed, including FASTA-derived GANTC: ", nrow(known)),
  "",
  "## Potato addressed",
  "This script tests whether atlas candidates recover known Caulobacter noncoding/regulatory annotations. It does not invent known-element catalogs; external files must be supplied by the author. GANTC motifs are derived directly from real FASTA inputs when available.",
  "",
  "## Key outputs",
  "- `known_annotation_catalog_standardized.csv`",
  "- `known_element_recovery_by_class_and_window.csv`",
  "- `candidate_tier_known_annotation_hit_summary.csv`",
  "- `candidate_known_annotation_pairwise_distances.csv`",
  "",
  "## Claim boundary",
  "Recovery of known annotations calibrates biological resolving power. It is not functional validation of novel candidates and low recovery of single-copy elements is expected for a repeat-first atlas."
)
writeLines(report_lines, file.path(REPORT_DIR, "10c_known_element_recovery_report.md"))
message("Script 10C complete. Outputs: ", OUT_DIR)
