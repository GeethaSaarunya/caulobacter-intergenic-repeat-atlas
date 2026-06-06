# =============================================================================
# 07_elyP1_cross_genome_conservation_alignment.R
# Ely Paper 1 thesis / Caulobacter intergenic hairpin-repeat pipeline
#
# Purpose:
#   Add the honest conservation + sequence-alignment layer after Scripts 04-06.
#
# Potato-mode boundary:
#   - Script 04 defines primary repeats by WITHIN-genome recurrence.
#   - Script 05 predicts hairpin-forming windows within those primary repeats.
#   - Script 06 prioritizes/ranks candidates after seeing that hairpin positivity is common.
#   - Script 07 asks which prioritized hairpin-repeat candidates/families have DIRECT
#     cross-genome BLAST support and creates alignment-ready / optional within-R MSA outputs.
#
# This script may say:
#   "direct cross-genome homolog support", "alignment-ready candidate set",
#   "sequence/structure-informed conservation layer", "candidate conservation signal".
#
# This script must NOT say:
#   "validated conserved functional motif", "hairpins cause recombination",
#   "phage-host mechanism", or "all cross-genome homologs are primary repeats".
# =============================================================================

rm(list = ls())

# -----------------------------------------------------------------------------
# 0. Project setup
# -----------------------------------------------------------------------------

setwd("~/Desktop/Ely")

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("Package 'data.table' is required. Install with install.packages('data.table').")
  }
  library(data.table)
})

BASE_DIR <- normalizePath("~/Desktop/Ely", mustWork = TRUE)
OUTPUT_ROOT <- file.path(BASE_DIR, "outputs_elyP1_paper1_thesis")
INPUT_DIR_03 <- file.path(OUTPUT_ROOT, "03_intergenic")
INPUT_DIR_04 <- file.path(OUTPUT_ROOT, "04_intergenic_repeats")
INPUT_DIR_05 <- file.path(OUTPUT_ROOT, "05_hairpin_candidates")
INPUT_DIR_06 <- file.path(OUTPUT_ROOT, "06_ranked_hairpin_repeats")
OUTPUT_DIR <- file.path(OUTPUT_ROOT, "07_conservation_alignment")
ALIGN_INPUT_DIR <- file.path(OUTPUT_DIR, "alignment_input_fastas_by_family")
ALIGN_OUTPUT_DIR <- file.path(OUTPUT_DIR, "msa_alignments_by_family")
HAIRPIN_ALIGN_INPUT_DIR <- file.path(OUTPUT_DIR, "hairpin_window_alignment_input_fastas_by_family")
HAIRPIN_ALIGN_OUTPUT_DIR <- file.path(OUTPUT_DIR, "hairpin_window_msa_alignments_by_family")
LOG_DIR <- file.path(OUTPUT_ROOT, "logs")

for (d in c(OUTPUT_ROOT, OUTPUT_DIR, ALIGN_INPUT_DIR, ALIGN_OUTPUT_DIR,
            HAIRPIN_ALIGN_INPUT_DIR, HAIRPIN_ALIGN_OUTPUT_DIR, LOG_DIR)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

SCRIPT_NAME <- "07_elyP1_cross_genome_conservation_alignment.R"
RUN_STARTED <- Sys.time()

# -----------------------------------------------------------------------------
# 1. User-configurable parameters
# -----------------------------------------------------------------------------

get_env_int <- function(x, default) {
  val <- Sys.getenv(x, unset = NA_character_)
  if (is.na(val) || !nzchar(val)) return(default)
  out <- suppressWarnings(as.integer(val))
  if (is.na(out)) default else out
}

get_env_num <- function(x, default) {
  val <- Sys.getenv(x, unset = NA_character_)
  if (is.na(val) || !nzchar(val)) return(default)
  out <- suppressWarnings(as.numeric(val))
  if (is.na(out)) default else out
}

get_env_chr <- function(x, default) {
  val <- Sys.getenv(x, unset = NA_character_)
  if (is.na(val) || !nzchar(val)) default else val
}

get_env_bool <- function(x, default = FALSE) {
  val <- tolower(Sys.getenv(x, unset = ifelse(default, "true", "false")))
  val %in% c("true", "t", "1", "yes", "y")
}

PARALLEL_CORES <- max(1L, get_env_int("ELYP1_CORES", 4L))
WRITE_DUCKDB <- get_env_bool("ELYP1_WRITE_DUCKDB", TRUE)
RUN_MSA <- get_env_bool("ELYP1_RUN_MSA", TRUE)
ALIGN_HAIRPIN_WINDOWS <- get_env_bool("ELYP1_ALIGN_HAIRPIN_WINDOWS", TRUE)
MSA_PARALLEL <- get_env_bool("ELYP1_MSA_PARALLEL", FALSE)

# MSA is intentionally limited to prioritized families.
# Do not align every intergenic sequence; that recreates the noisy thesis-era potato.
MAX_FAMILIES_TO_ALIGN <- get_env_int("ELYP1_MSA_MAX_FAMILIES", 40L)
MAX_SEQS_PER_FAMILY <- get_env_int("ELYP1_MSA_MAX_SEQS_PER_FAMILY", 150L)
MAX_PRIMARY_SEQS_PER_FAMILY <- get_env_int("ELYP1_MSA_MAX_PRIMARY_SEQS_PER_FAMILY", 100L)
MAX_CROSS_SEQS_PER_FAMILY <- get_env_int("ELYP1_MSA_MAX_CROSS_SEQS_PER_FAMILY", 50L)
MIN_SEQS_FOR_MSA <- get_env_int("ELYP1_MSA_MIN_SEQS", 2L)

# Cross-genome support sensitivity thresholds.
STRONG_CROSS_MIN_PIDENT <- get_env_num("ELYP1_STRONG_CROSS_MIN_PIDENT", 90)
STRONG_CROSS_MIN_ALIGN_BP <- get_env_num("ELYP1_STRONG_CROSS_MIN_ALIGN_BP", 30)
LONG_CROSS_MIN_ALIGN_BP <- get_env_num("ELYP1_LONG_CROSS_MIN_ALIGN_BP", 50)
HIGH_COV_MIN_ONE_SIDE_COV <- get_env_num("ELYP1_HIGH_COV_MIN_ONE_SIDE_COV", 0.50)

# MSA package preference. Options: auto, DECIPHER, msa, none.
MSA_METHOD <- get_env_chr("ELYP1_MSA_METHOD", "auto")
MSA_PACKAGE_METHOD <- get_env_chr("ELYP1_MSA_PACKAGE_METHOD", "ClustalOmega")

# -----------------------------------------------------------------------------
# 2. Helpers
# -----------------------------------------------------------------------------

first_existing <- function(paths, label) {
  ok <- paths[file.exists(paths)]
  if (length(ok) == 0L) {
    stop("Missing required input for ", label, ":\n", paste(paths, collapse = "\n"))
  }
  ok[[1L]]
}

safe_fread <- function(path, ...) {
  if (!file.exists(path)) stop("Missing file: ", path)
  data.table::fread(path, showProgress = FALSE, ...)
}

safe_fwrite <- function(dt, path, ...) {
  if (is.null(dt)) dt <- data.table(.empty_placeholder = character())
  if (!is.data.table(dt)) dt <- as.data.table(dt)
  if (ncol(dt) == 0L) dt <- data.table(.empty_placeholder = character())
  data.table::fwrite(dt, path, ...)
}

safe_db_write <- function(con, name, dt) {
  if (is.null(dt)) dt <- data.table(.empty_placeholder = character())
  if (!is.data.table(dt)) dt <- as.data.table(dt)
  if (ncol(dt) == 0L) dt <- data.table(.empty_placeholder = character())
  DBI::dbWriteTable(con, name, as.data.frame(dt), overwrite = TRUE)
}

clean_seq_id <- function(x) {
  x <- as.character(x)
  x[is.na(x) | !nzchar(x)] <- "NA"
  x <- gsub("[^A-Za-z0-9_.|:-]+", "_", x)
  x <- gsub("_+", "_", x)
  x
}

safe_numeric <- function(x, default = NA_real_) {
  out <- suppressWarnings(as.numeric(x))
  out[is.na(out)] <- default
  out
}

safe_integer <- function(x, default = NA_integer_) {
  out <- suppressWarnings(as.integer(x))
  out[is.na(out)] <- default
  out
}

safe_unique_paste <- function(x) {
  x <- sort(unique(as.character(x[!is.na(x) & nzchar(as.character(x))])))
  if (length(x) == 0L) "" else paste(x, collapse = ";")
}

standardize_family_ids <- function(dt) {
  if (!is.data.table(dt)) dt <- as.data.table(dt)
  if (!"repeat_family_id" %in% names(dt) && "primary_repeat_family_id" %in% names(dt)) {
    dt[, repeat_family_id := primary_repeat_family_id]
  }
  if (!"primary_repeat_family_id" %in% names(dt) && "repeat_family_id" %in% names(dt)) {
    dt[, primary_repeat_family_id := repeat_family_id]
  }
  dt
}

run_parallel <- function(X, FUN, cores = 1L) {
  if (cores <= 1L || .Platform$OS.type == "windows") {
    lapply(X, FUN)
  } else {
    parallel::mclapply(X, FUN, mc.cores = cores)
  }
}

write_fasta_dt <- function(dt, id_col, seq_col, file, header_cols = character()) {
  if (is.null(dt) || nrow(dt) == 0L) {
    writeLines(character(0), file)
    return(invisible(FALSE))
  }
  if (!id_col %in% names(dt)) stop("Missing FASTA id column: ", id_col)
  if (!seq_col %in% names(dt)) stop("Missing FASTA sequence column: ", seq_col)
  header_cols <- intersect(header_cols, names(dt))

  con <- file(file, open = "wt")
  on.exit(close(con), add = TRUE)

  for (ii in seq_len(nrow(dt))) {
    id <- clean_seq_id(as.character(dt[[id_col]][ii]))
    header_bits <- character(0)
    if (length(header_cols) > 0L) {
      header_bits <- paste0(header_cols, "=", vapply(header_cols, function(cc) {
        val <- as.character(dt[[cc]][ii])
        val[is.na(val)] <- "NA"
        gsub("[[:space:];]+", "_", val)
      }, character(1L)))
    }
    header <- paste(c(id, header_bits), collapse = " ")
    seq <- toupper(gsub("[^ACGTNacgtn-]", "N", as.character(dt[[seq_col]][ii])))
    writeLines(paste0(">", header), con)
    if (nchar(seq) == 0L || is.na(seq)) {
      writeLines("N", con)
    } else {
      starts <- seq(1L, nchar(seq), by = 80L)
      for (st in starts) writeLines(substr(seq, st, min(st + 79L, nchar(seq))), con)
    }
  }
  invisible(TRUE)
}

mean_pairwise_identity <- function(aligned_strings, max_pairs = 5000L) {
  n <- length(aligned_strings)
  if (n < 2L) return(NA_real_)
  pairs <- utils::combn(seq_len(n), 2L)
  if (ncol(pairs) > max_pairs) {
    set.seed(7L)
    pairs <- pairs[, sample(seq_len(ncol(pairs)), max_pairs), drop = FALSE]
  }
  vals <- rep(NA_real_, ncol(pairs))
  for (jj in seq_len(ncol(pairs))) {
    a <- strsplit(aligned_strings[pairs[1L, jj]], "", fixed = TRUE)[[1L]]
    b <- strsplit(aligned_strings[pairs[2L, jj]], "", fixed = TRUE)[[1L]]
    keep <- !(a %in% c("-", ".")) & !(b %in% c("-", "."))
    if (sum(keep) > 0L) vals[jj] <- mean(a[keep] == b[keep])
  }
  as.numeric(mean(vals, na.rm = TRUE))
}

alignment_metrics <- function(aligned_strings) {
  if (length(aligned_strings) == 0L) {
    return(data.table(
      alignment_width = as.integer(0),
      mean_column_conservation = as.numeric(NA),
      median_column_conservation = as.numeric(NA),
      min_column_conservation = as.numeric(NA),
      pct_columns_ge_80_consensus = as.numeric(NA),
      mean_gap_fraction = as.numeric(NA),
      mean_pairwise_identity = as.numeric(NA)
    ))
  }
  split <- strsplit(as.character(aligned_strings), "", fixed = TRUE)
  widths <- vapply(split, length, integer(1L))
  if (length(unique(widths)) != 1L) {
    return(data.table(
      alignment_width = as.integer(max(widths)),
      mean_column_conservation = as.numeric(NA),
      median_column_conservation = as.numeric(NA),
      min_column_conservation = as.numeric(NA),
      pct_columns_ge_80_consensus = as.numeric(NA),
      mean_gap_fraction = as.numeric(NA),
      mean_pairwise_identity = as.numeric(NA)
    ))
  }
  mat <- do.call(rbind, split)
  cons <- rep(NA_real_, ncol(mat))
  gaps <- rep(NA_real_, ncol(mat))
  for (cc in seq_len(ncol(mat))) {
    col <- toupper(mat[, cc])
    gaps[cc] <- mean(col %in% c("-", "."), na.rm = TRUE)
    bases <- col[!(col %in% c("-", "."))]
    if (length(bases) > 0L) {
      tab <- table(bases)
      cons[cc] <- as.numeric(max(tab) / sum(tab))
    }
  }
  data.table(
    alignment_width = as.integer(ncol(mat)),
    mean_column_conservation = as.numeric(mean(cons, na.rm = TRUE)),
    median_column_conservation = as.numeric(stats::median(cons, na.rm = TRUE)),
    min_column_conservation = as.numeric(min(cons, na.rm = TRUE)),
    pct_columns_ge_80_consensus = as.numeric(mean(cons >= 0.80, na.rm = TRUE)),
    mean_gap_fraction = as.numeric(mean(gaps, na.rm = TRUE)),
    mean_pairwise_identity = as.numeric(mean_pairwise_identity(aligned_strings))
  )
}

run_msa_one <- function(seq_dt, family_id, alignment_type = "whole_repeat") {
  seq_dt <- as.data.table(seq_dt)
  out_prefix <- paste0(clean_seq_id(family_id), "__", alignment_type)
  input_dir <- if (alignment_type == "hairpin_window") HAIRPIN_ALIGN_INPUT_DIR else ALIGN_INPUT_DIR
  output_dir <- if (alignment_type == "hairpin_window") HAIRPIN_ALIGN_OUTPUT_DIR else ALIGN_OUTPUT_DIR
  fasta_in <- file.path(input_dir, paste0(out_prefix, "__input.fasta"))
  aln_out <- file.path(output_dir, paste0(out_prefix, "__msa.fasta"))

  if (!"alignment_seq_id" %in% names(seq_dt)) {
    seq_dt[, alignment_seq_id := paste(genome_id, intergenic_id, seq_len(.N), sep = "|")]
  }
  if (!"alignment_sequence" %in% names(seq_dt)) {
    stop("Missing alignment_sequence column")
  }

  seq_dt <- seq_dt[!is.na(alignment_sequence) & nzchar(alignment_sequence)]
  seq_dt[, alignment_sequence := toupper(gsub("[^ACGTNacgtn]", "N", alignment_sequence))]
  seq_dt <- unique(seq_dt, by = c("alignment_seq_id", "alignment_sequence"))

  write_fasta_dt(
    seq_dt,
    id_col = "alignment_seq_id",
    seq_col = "alignment_sequence",
    file = fasta_in,
    header_cols = intersect(c("source_role", "genome_id", "intergenic_id", "repeat_candidate_id", "candidate_priority_tier"), names(seq_dt))
  )

  base_result <- data.table(
    repeat_family_id = as.character(family_id),
    alignment_type = alignment_type,
    n_sequences_input = as.integer(nrow(seq_dt)),
    n_genomes_input = as.integer(if ("genome_id" %in% names(seq_dt)) uniqueN(seq_dt$genome_id) else NA_integer_),
    input_fasta = fasta_in,
    msa_fasta = aln_out,
    msa_status = "NOT_RUN",
    msa_engine = NA_character_,
    msa_message = NA_character_
  )

  if (!RUN_MSA || tolower(MSA_METHOD) == "none") {
    base_result[, `:=`(msa_status = "SKIPPED_BY_USER", msa_message = "ELYP1_RUN_MSA=false or ELYP1_MSA_METHOD=none")]
    return(base_result)
  }
  if (nrow(seq_dt) < MIN_SEQS_FOR_MSA) {
    base_result[, `:=`(msa_status = "SKIPPED_TOO_FEW_SEQUENCES", msa_message = paste0("n<", MIN_SEQS_FOR_MSA))]
    return(base_result)
  }
  if (nrow(seq_dt) > MAX_SEQS_PER_FAMILY) {
    base_result[, `:=`(msa_status = "SKIPPED_TOO_MANY_SEQUENCES", msa_message = paste0("n>", MAX_SEQS_PER_FAMILY))]
    return(base_result)
  }
  if (!requireNamespace("Biostrings", quietly = TRUE)) {
    base_result[, `:=`(msa_status = "SKIPPED_NO_BIOSTRINGS", msa_message = "Install Biostrings via BiocManager")]
    return(base_result)
  }

  dna <- Biostrings::DNAStringSet(seq_dt$alignment_sequence)
  names(dna) <- clean_seq_id(seq_dt$alignment_seq_id)

  aligned_strings <- NULL
  engine <- NA_character_
  msg <- NA_character_

  if (tolower(MSA_METHOD) %in% c("auto", "decipher") && requireNamespace("DECIPHER", quietly = TRUE)) {
    engine <- "DECIPHER::AlignSeqs"
    aligned_obj <- tryCatch(
      DECIPHER::AlignSeqs(dna, processors = 1L, verbose = FALSE),
      error = function(e) e
    )
    if (inherits(aligned_obj, "error")) {
      msg <- paste("DECIPHER failed:", conditionMessage(aligned_obj))
      aligned_strings <- NULL
    } else {
      aligned_strings <- as.character(aligned_obj)
      names(aligned_strings) <- names(aligned_obj)
      try(Biostrings::writeXStringSet(aligned_obj, filepath = aln_out), silent = TRUE)
    }
  }

  if (is.null(aligned_strings) && tolower(MSA_METHOD) %in% c("auto", "msa") && requireNamespace("msa", quietly = TRUE)) {
    engine <- paste0("msa::msa/", MSA_PACKAGE_METHOD)
    aligned_obj <- tryCatch(
      msa::msa(dna, method = MSA_PACKAGE_METHOD, order = "input"),
      error = function(e) e
    )
    if (inherits(aligned_obj, "error")) {
      msg <- paste("msa failed:", conditionMessage(aligned_obj))
      aligned_strings <- NULL
    } else {
      aligned_strings <- tryCatch(as.character(aligned_obj), error = function(e) NULL)
      if (!is.null(aligned_strings)) {
        names(aligned_strings) <- names(dna)
        con <- file(aln_out, open = "wt")
        on.exit(close(con), add = TRUE)
        for (ii in seq_along(aligned_strings)) {
          writeLines(paste0(">", clean_seq_id(names(aligned_strings)[ii])), con)
          s <- aligned_strings[ii]
          starts <- seq(1L, nchar(s), by = 80L)
          for (st in starts) writeLines(substr(s, st, min(st + 79L, nchar(s))), con)
        }
      }
    }
  }

  if (is.null(aligned_strings)) {
    base_result[, `:=`(
      msa_status = "SKIPPED_NO_WORKING_MSA_ENGINE",
      msa_engine = engine,
      msa_message = ifelse(is.na(msg), "Install DECIPHER or msa", msg)
    )]
    return(base_result)
  }

  met <- alignment_metrics(aligned_strings)
  cbind(
    base_result[, `:=`(
      msa_status = "PASS",
      msa_engine = engine,
      msa_message = "Alignment completed"
    )],
    met
  )
}

# -----------------------------------------------------------------------------
# 3. Inputs
# -----------------------------------------------------------------------------

message("Reading Script 04-06 outputs...")

ranked_candidates_path <- first_existing(c(
  file.path(INPUT_DIR_06, "ranked_hairpin_repeat_candidates_all.csv"),
  file.path(BASE_DIR, "ranked_hairpin_repeat_candidates_all.csv")
), "Script 06 ranked candidates")

ranked_families_path <- first_existing(c(
  file.path(INPUT_DIR_06, "ranked_hairpin_repeat_families.csv"),
  file.path(BASE_DIR, "ranked_hairpin_repeat_families.csv")
), "Script 06 ranked families")

best_pairs_path <- first_existing(c(
  file.path(INPUT_DIR_04, "blast_filtered_best_pairs.tsv"),
  file.path(BASE_DIR, "blast_filtered_best_pairs.tsv")
), "Script 04 filtered best BLAST pairs")

intergenic_seq_path <- first_existing(c(
  file.path(INPUT_DIR_04, "intergenic_regions_with_repeat_flags.csv"),
  file.path(INPUT_DIR_03, "intergenic_regions_all.csv"),
  file.path(BASE_DIR, "intergenic_regions_with_repeat_flags.csv"),
  file.path(BASE_DIR, "intergenic_regions_all.csv")
), "intergenic sequence table")

best_hairpin_path <- first_existing(c(
  file.path(INPUT_DIR_05, "best_hairpin_per_repeat_candidate.csv"),
  file.path(BASE_DIR, "best_hairpin_per_repeat_candidate.csv")
), "Script 05 best hairpin per repeat candidate")

cand <- standardize_family_ids(safe_fread(ranked_candidates_path))
fam_rank <- standardize_family_ids(safe_fread(ranked_families_path))
edges <- safe_fread(best_pairs_path, sep = "\t")
intergenic_seq <- safe_fread(intergenic_seq_path)
best_hp <- standardize_family_ids(safe_fread(best_hairpin_path))

needed_cand <- c("blast_id", "repeat_candidate_id", "repeat_family_id", "genome_id", "intergenic_id", "sequence")
missing_cand <- setdiff(needed_cand, names(cand))
if (length(missing_cand) > 0L) stop("Missing required columns in ranked candidates: ", paste(missing_cand, collapse = ", "))

needed_edges <- c("qseqid", "sseqid", "q_genome_id", "s_genome_id", "hit_scope", "pident", "align_bp", "evalue", "bitscore")
missing_edges <- setdiff(needed_edges, names(edges))
if (length(missing_edges) > 0L) stop("Missing required columns in BLAST best pairs: ", paste(missing_edges, collapse = ", "))

if (!"blast_id" %in% names(intergenic_seq)) {
  if (all(c("genome_id", "intergenic_id") %in% names(intergenic_seq))) {
    intergenic_seq[, blast_id := paste(genome_id, gsub("__", "_", intergenic_id), sep = "_")]
  } else {
    stop("intergenic sequence table needs blast_id or genome_id + intergenic_id")
  }
}
if (!"sequence" %in% names(intergenic_seq)) stop("intergenic sequence table is missing sequence column")

# Make important columns exist even when older outputs lacked them.
for (cc in c("candidate_priority_tier", "candidate_priority_score", "candidate_rank_overall",
             "candidate_rank_within_family", "best_stringent_hairpin", "sensitivity_high_confidence_combined")) {
  if (!cc %in% names(cand)) cand[, (cc) := NA]
}
for (cc in c("family_priority_tier", "family_priority_score", "family_rank_overall")) {
  if (!cc %in% names(fam_rank)) fam_rank[, (cc) := NA]
}
if (!"pair_id" %in% names(edges)) {
  edges[, pair_id := paste(pmin(qseqid, sseqid), pmax(qseqid, sseqid), sep = "||")]
}
for (cc in c("pident", "align_bp", "evalue", "bitscore", "max_one_side_cov")) {
  if (cc %in% names(edges)) edges[, (cc) := suppressWarnings(as.numeric(get(cc)))]
}

# Correct old Script 05 issue: best_hp repeat_family_id may be blank/NA.
# Candidate table is the source of truth for family IDs.
if (!"repeat_family_id" %in% names(best_hp) || all(is.na(best_hp$repeat_family_id))) {
  if ("repeat_family_id" %in% names(best_hp)) best_hp[, repeat_family_id := NULL]
  best_hp <- merge(
    best_hp,
    unique(cand[, .(repeat_candidate_id, repeat_family_id, primary_repeat_family_id, genome_id_cand = genome_id, intergenic_id_cand = intergenic_id)]),
    by = "repeat_candidate_id",
    all.x = TRUE
  )
}
if (!"hairpin_window_sequence" %in% names(best_hp)) best_hp[, hairpin_window_sequence := NA_character_]

# -----------------------------------------------------------------------------
# 4. Direct cross-genome support for primary hairpin-repeat candidates
# -----------------------------------------------------------------------------

message("Building direct cross-genome support tables...")

cross_edges <- edges[hit_scope == "cross_genome"]

primary_map <- unique(cand[, .(
  blast_id,
  repeat_candidate_id,
  repeat_family_id,
  primary_repeat_family_id,
  primary_genome_id = genome_id,
  primary_intergenic_id = intergenic_id,
  candidate_priority_tier,
  candidate_priority_score,
  candidate_rank_overall,
  candidate_rank_within_family,
  best_stringent_hairpin,
  sensitivity_high_confidence_combined
)])

q_primary <- merge(cross_edges, primary_map, by.x = "qseqid", by.y = "blast_id", all = FALSE, allow.cartesian = TRUE)
if (nrow(q_primary) > 0L) {
  q_primary[, `:=`(
    primary_blast_id = qseqid,
    partner_blast_id = sseqid,
    partner_genome_id = s_genome_id,
    partner_intergenic_id = if ("s_intergenic_id" %in% names(q_primary)) s_intergenic_id else NA_character_,
    primary_side = "query"
  )]
}

s_primary <- merge(cross_edges, primary_map, by.x = "sseqid", by.y = "blast_id", all = FALSE, allow.cartesian = TRUE)
if (nrow(s_primary) > 0L) {
  s_primary[, `:=`(
    primary_blast_id = sseqid,
    partner_blast_id = qseqid,
    partner_genome_id = q_genome_id,
    partner_intergenic_id = if ("q_intergenic_id" %in% names(s_primary)) q_intergenic_id else NA_character_,
    primary_side = "subject"
  )]
}

cross_links <- rbindlist(list(q_primary, s_primary), use.names = TRUE, fill = TRUE)
if (nrow(cross_links) > 0L) {
  for (cc in c("pident", "align_bp", "evalue", "bitscore", "max_one_side_cov")) {
    if (cc %in% names(cross_links)) cross_links[, (cc) := suppressWarnings(as.numeric(get(cc)))]
  }
  cross_links[, strong_cross_hit := as.logical(pident >= STRONG_CROSS_MIN_PIDENT & align_bp >= STRONG_CROSS_MIN_ALIGN_BP)]
  cross_links[, long_cross_hit := as.logical(align_bp >= LONG_CROSS_MIN_ALIGN_BP)]
  if ("max_one_side_cov" %in% names(cross_links)) {
    cross_links[, high_coverage_hit := as.logical(max_one_side_cov >= HIGH_COV_MIN_ONE_SIDE_COV)]
  } else {
    cross_links[, high_coverage_hit := NA]
  }
  cross_links <- unique(cross_links, by = c("repeat_family_id", "primary_blast_id", "partner_blast_id", "pair_id"))
} else {
  cross_links <- data.table(
    repeat_candidate_id = character(), repeat_family_id = character(), primary_blast_id = character(), partner_blast_id = character(),
    partner_genome_id = character(), partner_intergenic_id = character(), pair_id = character(),
    pident = numeric(), align_bp = numeric(), evalue = numeric(), bitscore = numeric(), max_one_side_cov = numeric(),
    strong_cross_hit = logical(), long_cross_hit = logical(), high_coverage_hit = logical()
  )
}

candidate_cross_summary <- if (nrow(cross_links) > 0L) {
  cross_links[, .(
    n_direct_cross_partner_regions = as.integer(uniqueN(partner_blast_id)),
    n_direct_cross_partner_genomes = as.integer(uniqueN(partner_genome_id)),
    direct_cross_partner_genomes = safe_unique_paste(partner_genome_id),
    best_cross_align_bp = as.numeric(max(align_bp, na.rm = TRUE)),
    best_cross_pident = as.numeric(max(pident, na.rm = TRUE)),
    best_cross_bitscore = as.numeric(max(bitscore, na.rm = TRUE)),
    best_cross_evalue = as.numeric(min(evalue, na.rm = TRUE)),
    n_strong_cross_hits = as.integer(sum(strong_cross_hit, na.rm = TRUE)),
    n_long_cross_hits = as.integer(sum(long_cross_hit, na.rm = TRUE)),
    n_high_coverage_hits = as.integer(sum(high_coverage_hit, na.rm = TRUE))
  ), by = .(repeat_candidate_id, primary_blast_id, repeat_family_id)]
} else {
  data.table(
    repeat_candidate_id = character(), primary_blast_id = character(), repeat_family_id = character(),
    n_direct_cross_partner_regions = integer(), n_direct_cross_partner_genomes = integer(), direct_cross_partner_genomes = character(),
    best_cross_align_bp = numeric(), best_cross_pident = numeric(), best_cross_bitscore = numeric(), best_cross_evalue = numeric(),
    n_strong_cross_hits = integer(), n_long_cross_hits = integer(), n_high_coverage_hits = integer()
  )
}

cand_cons <- merge(
  cand,
  candidate_cross_summary,
  by.x = c("repeat_candidate_id", "blast_id", "repeat_family_id"),
  by.y = c("repeat_candidate_id", "primary_blast_id", "repeat_family_id"),
  all.x = TRUE
)

zero_int_cols <- c("n_direct_cross_partner_regions", "n_direct_cross_partner_genomes", "n_strong_cross_hits", "n_long_cross_hits", "n_high_coverage_hits")
for (cc in intersect(zero_int_cols, names(cand_cons))) set(cand_cons, which(is.na(cand_cons[[cc]])), cc, 0L)
if ("direct_cross_partner_genomes" %in% names(cand_cons)) set(cand_cons, which(is.na(cand_cons$direct_cross_partner_genomes)), "direct_cross_partner_genomes", "")

cand_cons[, has_direct_cross_genome_support := n_direct_cross_partner_regions > 0L]
cand_cons[, has_strong_cross_genome_support := n_strong_cross_hits > 0L]
cand_cons[, has_long_cross_genome_support := n_long_cross_hits > 0L]
cand_cons[, has_high_coverage_cross_support := n_high_coverage_hits > 0L]
cand_cons[, total_genomes_with_direct_support := as.integer(1L + n_direct_cross_partner_genomes)]
cand_cons[, conservation_support_class := fifelse(
  n_direct_cross_partner_genomes == 0L, "within_genome_repeat_only",
  fifelse(total_genomes_with_direct_support >= 5L, "direct_cross_support_5to6_genomes",
          fifelse(total_genomes_with_direct_support >= 3L, "direct_cross_support_3to4_genomes", "direct_cross_support_2_genomes"))
)]

# -----------------------------------------------------------------------------
# 5. Family-level conservation summaries
# -----------------------------------------------------------------------------

family_cross_summary <- if (nrow(cross_links) > 0L) {
  cross_links[, .(
    n_direct_cross_edges = as.integer(uniqueN(pair_id)),
    n_primary_candidates_with_cross_support = as.integer(uniqueN(repeat_candidate_id)),
    n_direct_cross_partner_regions = as.integer(uniqueN(partner_blast_id)),
    n_direct_cross_partner_genomes = as.integer(uniqueN(partner_genome_id)),
    direct_cross_partner_genomes = safe_unique_paste(partner_genome_id),
    best_cross_align_bp = as.numeric(max(align_bp, na.rm = TRUE)),
    best_cross_pident = as.numeric(max(pident, na.rm = TRUE)),
    best_cross_bitscore = as.numeric(max(bitscore, na.rm = TRUE)),
    best_cross_evalue = as.numeric(min(evalue, na.rm = TRUE)),
    n_strong_cross_hits = as.integer(sum(strong_cross_hit, na.rm = TRUE)),
    n_long_cross_hits = as.integer(sum(long_cross_hit, na.rm = TRUE)),
    n_high_coverage_hits = as.integer(sum(high_coverage_hit, na.rm = TRUE))
  ), by = repeat_family_id]
} else {
  data.table(
    repeat_family_id = character(), n_direct_cross_edges = integer(), n_primary_candidates_with_cross_support = integer(),
    n_direct_cross_partner_regions = integer(), n_direct_cross_partner_genomes = integer(), direct_cross_partner_genomes = character(),
    best_cross_align_bp = numeric(), best_cross_pident = numeric(), best_cross_bitscore = numeric(), best_cross_evalue = numeric(),
    n_strong_cross_hits = integer(), n_long_cross_hits = integer(), n_high_coverage_hits = integer()
  )
}

family_base <- cand_cons[, {
  score <- suppressWarnings(as.numeric(candidate_priority_score))
  score2 <- score
  score2[is.na(score2)] <- -Inf
  if (length(score2) == 0L || all(is.infinite(score2) & score2 < 0)) {
    top_i <- 1L
    best_score <- NA_real_
  } else {
    top_i <- which.max(score2)
    best_score <- as.numeric(score[top_i])
  }
  .(
    n_primary_repeat_candidates = as.integer(.N),
    n_primary_genomes = as.integer(uniqueN(genome_id)),
    primary_genomes = safe_unique_paste(genome_id),
    n_tier1_candidates = as.integer(sum(grepl("Tier_1|Tier 1", candidate_priority_tier), na.rm = TRUE)),
    n_tier1_2_candidates = as.integer(sum(grepl("Tier_1|Tier_2|Tier 1|Tier 2", candidate_priority_tier), na.rm = TRUE)),
    n_high_confidence_candidates = as.integer(sum(sensitivity_high_confidence_combined %in% TRUE, na.rm = TRUE)),
    n_stringent_candidates = as.integer(sum(best_stringent_hairpin %in% TRUE, na.rm = TRUE)),
    best_candidate_priority_score = best_score,
    top_repeat_candidate_id = as.character(repeat_candidate_id[top_i]),
    top_genome_id = as.character(genome_id[top_i]),
    top_intergenic_id = as.character(intergenic_id[top_i])
  )
}, by = repeat_family_id]

family_cons <- merge(family_base, family_cross_summary, by = "repeat_family_id", all.x = TRUE)

# Add Script 06 family ranking columns if available.
fam_rank_cols <- intersect(c("repeat_family_id", "family_priority_tier", "family_priority_score", "family_rank_overall"), names(fam_rank))
if (length(fam_rank_cols) > 1L) {
  family_cons <- merge(family_cons, unique(fam_rank[, fam_rank_cols, with = FALSE], by = "repeat_family_id"), by = "repeat_family_id", all.x = TRUE)
}
for (cc in c("family_priority_tier", "family_priority_score", "family_rank_overall")) {
  if (!cc %in% names(family_cons)) family_cons[, (cc) := NA]
}

for (cc in c("n_direct_cross_edges", "n_primary_candidates_with_cross_support", "n_direct_cross_partner_regions", "n_direct_cross_partner_genomes", "n_strong_cross_hits", "n_long_cross_hits", "n_high_coverage_hits")) {
  if (cc %in% names(family_cons)) set(family_cons, which(is.na(family_cons[[cc]])), cc, 0L)
}
if ("direct_cross_partner_genomes" %in% names(family_cons)) set(family_cons, which(is.na(family_cons$direct_cross_partner_genomes)), "direct_cross_partner_genomes", "")

family_cons[, has_direct_cross_genome_support := n_direct_cross_partner_regions > 0L]
family_cons[, has_strong_cross_genome_support := n_strong_cross_hits > 0L]
family_cons[, has_long_cross_genome_support := n_long_cross_hits > 0L]
family_cons[, has_high_coverage_cross_support := n_high_coverage_hits > 0L]
family_cons[, total_genomes_with_direct_support := as.integer(1L + n_direct_cross_partner_genomes)]
family_cons[, pct_primary_candidates_with_cross_support := as.numeric(n_primary_candidates_with_cross_support / pmax(n_primary_repeat_candidates, 1L))]
family_cons[, conservation_support_class := fifelse(
  n_direct_cross_partner_genomes == 0L, "within_genome_repeat_family_only",
  fifelse(total_genomes_with_direct_support >= 5L, "direct_cross_support_5to6_genomes",
          fifelse(total_genomes_with_direct_support >= 3L, "direct_cross_support_3to4_genomes", "direct_cross_support_2_genomes"))
)]

family_cons[, conservation_alignment_score :=
              20 * as.numeric(has_direct_cross_genome_support) +
              15 * as.numeric(has_strong_cross_genome_support) +
              10 * as.numeric(has_long_cross_genome_support) +
              10 * as.numeric(has_high_coverage_cross_support) +
              5  * pmin(total_genomes_with_direct_support, 6L) +
              5  * log10(pmax(n_primary_candidates_with_cross_support, 1L)) +
              0.25 * safe_numeric(family_priority_score, 0)]

family_cons[, family_rank_for_alignment := frank(-conservation_alignment_score, ties.method = "first")]
setorder(family_cons, family_rank_for_alignment)

# -----------------------------------------------------------------------------
# 6. Conservation sensitivity summaries
# -----------------------------------------------------------------------------

sensitivity_definitions <- data.table(
  sensitivity_id = c(
    "C01_direct_cross_any",
    "C02_strong_cross_hit",
    "C03_long_cross_hit",
    "C04_high_coverage_cross",
    "C05_cross_support_3plus_genomes",
    "C06_high_confidence_plus_strong_cross",
    "C07_tier1_plus_direct_cross"
  ),
  what_was_done = c(
    "Any direct cross-genome BLAST partner for a primary repeat candidate/family.",
    paste0("At least one direct cross-genome hit with pident >= ", STRONG_CROSS_MIN_PIDENT, " and align_bp >= ", STRONG_CROSS_MIN_ALIGN_BP, "."),
    paste0("At least one direct cross-genome hit with align_bp >= ", LONG_CROSS_MIN_ALIGN_BP, "."),
    paste0("At least one direct cross-genome hit with one-side coverage >= ", HIGH_COV_MIN_ONE_SIDE_COV, "."),
    "Direct support spanning at least three total genomes including the primary genome.",
    "High-confidence Script 06 candidate/family plus strong direct cross-genome support.",
    "Tier 1 Script 06 candidate/family plus any direct cross-genome support."
  ),
  why_it_was_done = c(
    "Separate within-genome recurrence from cross-genome conservation support.",
    "Avoid treating weak short cross-genome BLAST hits as strong conservation.",
    "Test whether conservation persists when requiring longer aligned segments.",
    "Guard against tiny local matches that cover little of either sequence.",
    "Distinguish pairwise conservation from broader cross-genome support.",
    "Identify the cleanest combined structural-repeat-conservation candidates.",
    "Identify top-tier computational candidates with direct conservation support."
  )
)

candidate_sensitivity_summary <- data.table(
  sensitivity_id = sensitivity_definitions$sensitivity_id,
  n_candidates = c(
    sum(cand_cons$has_direct_cross_genome_support, na.rm = TRUE),
    sum(cand_cons$has_strong_cross_genome_support, na.rm = TRUE),
    sum(cand_cons$has_long_cross_genome_support, na.rm = TRUE),
    sum(cand_cons$has_high_coverage_cross_support, na.rm = TRUE),
    sum(cand_cons$total_genomes_with_direct_support >= 3L, na.rm = TRUE),
    sum((cand_cons$sensitivity_high_confidence_combined %in% TRUE) & cand_cons$has_strong_cross_genome_support, na.rm = TRUE),
    sum(grepl("Tier_1|Tier 1", cand_cons$candidate_priority_tier) & cand_cons$has_direct_cross_genome_support, na.rm = TRUE)
  )
)
candidate_sensitivity_summary[, pct_candidates := as.numeric(n_candidates / max(nrow(cand_cons), 1L))]

family_sensitivity_summary <- data.table(
  sensitivity_id = sensitivity_definitions$sensitivity_id,
  n_families = c(
    sum(family_cons$has_direct_cross_genome_support, na.rm = TRUE),
    sum(family_cons$has_strong_cross_genome_support, na.rm = TRUE),
    sum(family_cons$has_long_cross_genome_support, na.rm = TRUE),
    sum(family_cons$has_high_coverage_cross_support, na.rm = TRUE),
    sum(family_cons$total_genomes_with_direct_support >= 3L, na.rm = TRUE),
    sum(family_cons$n_high_confidence_candidates > 0L & family_cons$has_strong_cross_genome_support, na.rm = TRUE),
    sum(grepl("Family_Tier_1|Tier 1", family_cons$family_priority_tier) & family_cons$has_direct_cross_genome_support, na.rm = TRUE)
  )
)
family_sensitivity_summary[, pct_families := as.numeric(n_families / max(nrow(family_cons), 1L))]

family_conservation_class_summary <- family_cons[, .(
  n_families = as.integer(.N),
  n_primary_repeat_candidates = as.integer(sum(n_primary_repeat_candidates, na.rm = TRUE)),
  n_high_confidence_candidates = as.integer(sum(n_high_confidence_candidates, na.rm = TRUE)),
  n_stringent_candidates = as.integer(sum(n_stringent_candidates, na.rm = TRUE))
), by = conservation_support_class]
setorder(family_conservation_class_summary, conservation_support_class)

# -----------------------------------------------------------------------------
# 7. Build sequence sets for MSA/alignment-ready outputs
# -----------------------------------------------------------------------------

message("Selecting prioritized families for alignment...")

alignment_selection <- copy(family_cons)
alignment_selection[, selected_for_alignment := FALSE]
alignment_selection[, alignment_selection_reason := NA_character_]

cross_select <- alignment_selection[has_direct_cross_genome_support == TRUE]
setorder(cross_select, -conservation_alignment_score, family_rank_for_alignment)
selected_ids <- head(cross_select$repeat_family_id, MAX_FAMILIES_TO_ALIGN)

if (length(selected_ids) < MAX_FAMILIES_TO_ALIGN) {
  fill_ids <- alignment_selection[!repeat_family_id %in% selected_ids][order(family_rank_for_alignment)]$repeat_family_id
  selected_ids <- c(selected_ids, head(fill_ids, MAX_FAMILIES_TO_ALIGN - length(selected_ids)))
}
selected_ids <- unique(selected_ids)

alignment_selection[repeat_family_id %in% selected_ids, selected_for_alignment := TRUE]
alignment_selection[repeat_family_id %in% selected_ids & has_direct_cross_genome_support == TRUE,
                    alignment_selection_reason := "prioritized_direct_cross_supported_family"]
alignment_selection[repeat_family_id %in% selected_ids & has_direct_cross_genome_support != TRUE,
                    alignment_selection_reason := "top_within_genome_family_no_direct_cross_support"]
alignment_selection[, selected_alignment_rank := fifelse(selected_for_alignment, match(repeat_family_id, selected_ids), NA_integer_)]

partner_seq <- unique(intergenic_seq[, .(blast_id, partner_sequence = sequence)], by = "blast_id")

build_family_sequence_set <- function(fid) {
  primary <- cand_cons[repeat_family_id == fid]
  if (nrow(primary) > 0L) {
    primary[, rank_order_tmp := safe_numeric(candidate_rank_within_family, 1e9)]
    primary[, score_order_tmp := safe_numeric(candidate_priority_score, 0)]
    setorder(primary, rank_order_tmp, -score_order_tmp)
    primary <- head(primary, MAX_PRIMARY_SEQS_PER_FAMILY)
    primary_seq <- primary[, .(
      repeat_family_id,
      blast_id,
      repeat_candidate_id,
      genome_id,
      intergenic_id,
      sequence,
      source_role = "primary_within_genome_repeat_candidate",
      candidate_priority_tier,
      candidate_priority_score,
      candidate_rank_within_family,
      n_direct_cross_partner_regions,
      has_direct_cross_genome_support,
      has_strong_cross_genome_support
    )]
  } else {
    primary_seq <- data.table()
  }

  cross <- cross_links[repeat_family_id == fid]
  if (nrow(cross) > 0L) {
    cross[, strong_order_tmp := as.integer(strong_cross_hit %in% TRUE)]
    cross[, bitscore_order_tmp := safe_numeric(bitscore, 0)]
    cross[, align_order_tmp := safe_numeric(align_bp, 0)]
    cross[, pident_order_tmp := safe_numeric(pident, 0)]
    setorder(cross, -strong_order_tmp, -bitscore_order_tmp, -align_order_tmp, -pident_order_tmp)
    cross <- unique(cross, by = "partner_blast_id")
    cross <- head(cross, MAX_CROSS_SEQS_PER_FAMILY)
    cross <- merge(cross, partner_seq, by.x = "partner_blast_id", by.y = "blast_id", all.x = TRUE)
    cross_seq <- cross[, .(
      repeat_family_id,
      blast_id = partner_blast_id,
      repeat_candidate_id = NA_character_,
      genome_id = partner_genome_id,
      intergenic_id = partner_intergenic_id,
      sequence = partner_sequence,
      source_role = "direct_cross_genome_homolog_partner",
      candidate_priority_tier = NA_character_,
      candidate_priority_score = NA_real_,
      candidate_rank_within_family = NA_integer_,
      n_direct_cross_partner_regions = NA_integer_,
      has_direct_cross_genome_support = TRUE,
      has_strong_cross_genome_support = strong_cross_hit
    )]
  } else {
    cross_seq <- data.table()
  }

  seqset <- rbindlist(list(primary_seq, cross_seq), use.names = TRUE, fill = TRUE)
  seqset <- seqset[!is.na(sequence) & nzchar(sequence)]
  seqset <- unique(seqset, by = c("blast_id", "sequence", "source_role"))
  if (nrow(seqset) > 0L) {
    seqset[, alignment_seq_id := clean_seq_id(paste(repeat_family_id, source_role, genome_id, intergenic_id, blast_id, sep = "|"))]
    seqset[, alignment_sequence := sequence]
    if (nrow(seqset) > MAX_SEQS_PER_FAMILY) {
      seqset[, source_order_tmp := fifelse(source_role == "primary_within_genome_repeat_candidate", 1L, 2L)]
      seqset[, rank_order_tmp := safe_numeric(candidate_rank_within_family, 1e9)]
      seqset[, score_order_tmp := safe_numeric(candidate_priority_score, 0)]
      setorder(seqset, source_order_tmp, rank_order_tmp, -score_order_tmp)
      seqset <- head(seqset, MAX_SEQS_PER_FAMILY)
      seqset[, c("source_order_tmp", "rank_order_tmp", "score_order_tmp") := NULL]
    }
  }
  seqset
}

build_family_hairpin_window_set <- function(fid) {
  hp <- best_hp[repeat_family_id == fid]
  if (nrow(hp) == 0L) return(data.table())
  hp <- hp[!is.na(hairpin_window_sequence) & nzchar(hairpin_window_sequence)]
  if (nrow(hp) == 0L) return(data.table())

  # Attach Script 06 rank fields from cand; do not trust old best_hp family IDs alone.
  add_cols <- unique(cand_cons[, .(
    repeat_candidate_id,
    repeat_family_id,
    candidate_priority_tier,
    candidate_priority_score,
    candidate_rank_within_family
  )])
  hp <- merge(hp, add_cols, by = c("repeat_candidate_id", "repeat_family_id"), all.x = TRUE, suffixes = c("", "_rank"))
  hp[, rank_order_tmp := safe_numeric(candidate_rank_within_family, 1e9)]
  hp[, hairpin_score_tmp := safe_numeric(hairpin_score, 0)]
  setorder(hp, rank_order_tmp, -hairpin_score_tmp)
  hp <- head(hp, min(MAX_PRIMARY_SEQS_PER_FAMILY, MAX_SEQS_PER_FAMILY))
  hp[, alignment_seq_id := clean_seq_id(paste(repeat_family_id, "hairpin_window", genome_id, intergenic_id, repeat_candidate_id, sep = "|"))]
  hp[, alignment_sequence := hairpin_window_sequence]
  hp[, source_role := "best_hairpin_window_primary_repeat"]
  hp[, .(
    repeat_family_id,
    blast_id = NA_character_,
    repeat_candidate_id,
    genome_id,
    intergenic_id,
    sequence = hairpin_window_sequence,
    source_role,
    candidate_priority_tier,
    candidate_priority_score,
    candidate_rank_within_family,
    alignment_seq_id,
    alignment_sequence
  )]
}

selected_families <- alignment_selection[selected_for_alignment == TRUE][order(selected_alignment_rank), repeat_family_id]

sequence_sets <- lapply(selected_families, build_family_sequence_set)

alignment_sequence_manifest_long <- rbindlist(sequence_sets, use.names = TRUE, fill = TRUE)

alignment_sequence_manifest <- rbindlist(lapply(seq_along(sequence_sets), function(ii) {
  ss <- sequence_sets[[ii]]
  if (nrow(ss) == 0L) {
    data.table(
      repeat_family_id = selected_families[ii],
      n_sequences = 0L,
      n_genomes = 0L,
      genomes = "",
      n_primary_sequences = 0L,
      n_cross_homolog_sequences = 0L
    )
  } else {
    data.table(
      repeat_family_id = selected_families[ii],
      n_sequences = as.integer(nrow(ss)),
      n_genomes = as.integer(uniqueN(ss$genome_id)),
      genomes = safe_unique_paste(ss$genome_id),
      n_primary_sequences = as.integer(sum(ss$source_role == "primary_within_genome_repeat_candidate", na.rm = TRUE)),
      n_cross_homolog_sequences = as.integer(sum(ss$source_role == "direct_cross_genome_homolog_partner", na.rm = TRUE))
    )
  }
}), use.names = TRUE, fill = TRUE)

# Hairpin window sequence sets.
hairpin_sequence_sets <- if (ALIGN_HAIRPIN_WINDOWS) lapply(selected_families, build_family_hairpin_window_set) else vector("list", length(selected_families))

hairpin_alignment_sequence_manifest_long <- rbindlist(hairpin_sequence_sets, use.names = TRUE, fill = TRUE)
hairpin_alignment_sequence_manifest <- rbindlist(lapply(seq_along(hairpin_sequence_sets), function(ii) {
  ss <- hairpin_sequence_sets[[ii]]
  if (nrow(ss) == 0L) {
    data.table(repeat_family_id = selected_families[ii], n_sequences = 0L, n_genomes = 0L, genomes = "")
  } else {
    data.table(
      repeat_family_id = selected_families[ii],
      n_sequences = as.integer(nrow(ss)),
      n_genomes = as.integer(uniqueN(ss$genome_id)),
      genomes = safe_unique_paste(ss$genome_id)
    )
  }
}), use.names = TRUE, fill = TRUE)

# -----------------------------------------------------------------------------
# 8. Optional MSA in R
# -----------------------------------------------------------------------------

message("Writing FASTA files and running optional MSA...")

msa_cores <- if (MSA_PARALLEL) PARALLEL_CORES else 1L
msa_results <- run_parallel(seq_along(sequence_sets), function(ii) {
  run_msa_one(sequence_sets[[ii]], selected_families[ii], "whole_repeat")
}, cores = msa_cores)
msa_alignment_metrics_by_family <- rbindlist(msa_results, use.names = TRUE, fill = TRUE)

if (ALIGN_HAIRPIN_WINDOWS) {
  hairpin_msa_results <- run_parallel(seq_along(hairpin_sequence_sets), function(ii) {
    run_msa_one(hairpin_sequence_sets[[ii]], selected_families[ii], "hairpin_window")
  }, cores = msa_cores)
  hairpin_window_msa_alignment_metrics_by_family <- rbindlist(hairpin_msa_results, use.names = TRUE, fill = TRUE)
} else {
  hairpin_window_msa_alignment_metrics_by_family <- data.table(
    repeat_family_id = character(), alignment_type = character(), n_sequences_input = integer(),
    n_genomes_input = integer(), input_fasta = character(), msa_fasta = character(),
    msa_status = character(), msa_engine = character(), msa_message = character()
  )
}

# Merge alignment metrics into family summary.
family_conservation_alignment_summary <- merge(
  family_cons,
  msa_alignment_metrics_by_family[, c("repeat_family_id", "alignment_type", "n_sequences_input", "n_genomes_input", "msa_status", "msa_engine", "alignment_width", "mean_column_conservation", "pct_columns_ge_80_consensus", "mean_gap_fraction", "mean_pairwise_identity"), with = FALSE],
  by = "repeat_family_id",
  all.x = TRUE
)

# Top review tables.
top_conserved_families_for_manual_review <- family_conservation_alignment_summary[
  has_direct_cross_genome_support == TRUE
][order(-conservation_alignment_score, family_rank_for_alignment)][1:min(.N, 50L)]

top_conserved_candidates_for_manual_review <- cand_cons[
  has_direct_cross_genome_support == TRUE
][order(-as.numeric(has_strong_cross_genome_support), -safe_numeric(candidate_priority_score, 0), candidate_rank_overall)][1:min(.N, 100L)]

# -----------------------------------------------------------------------------
# 9. Write outputs
# -----------------------------------------------------------------------------

message("Writing Script 07 outputs...")

run_config <- data.table(
  parameter = c(
    "script_name", "run_started", "base_dir", "run_msa", "align_hairpin_windows", "msa_parallel",
    "parallel_cores", "max_families_to_align", "max_seqs_per_family", "max_primary_seqs_per_family",
    "max_cross_seqs_per_family", "min_seqs_for_msa", "strong_cross_min_pident", "strong_cross_min_align_bp",
    "long_cross_min_align_bp", "high_cov_min_one_side_cov", "msa_method", "msa_package_method"
  ),
  value = as.character(c(
    SCRIPT_NAME, as.character(RUN_STARTED), BASE_DIR, RUN_MSA, ALIGN_HAIRPIN_WINDOWS, MSA_PARALLEL,
    PARALLEL_CORES, MAX_FAMILIES_TO_ALIGN, MAX_SEQS_PER_FAMILY, MAX_PRIMARY_SEQS_PER_FAMILY,
    MAX_CROSS_SEQS_PER_FAMILY, MIN_SEQS_FOR_MSA, STRONG_CROSS_MIN_PIDENT, STRONG_CROSS_MIN_ALIGN_BP,
    LONG_CROSS_MIN_ALIGN_BP, HIGH_COV_MIN_ONE_SIDE_COV, MSA_METHOD, MSA_PACKAGE_METHOD
  ))
)

safe_fwrite(run_config, file.path(OUTPUT_DIR, "07_conservation_alignment_config.csv"))
safe_fwrite(cross_links, file.path(OUTPUT_DIR, "direct_cross_genome_candidate_links.csv"))
safe_fwrite(cand_cons, file.path(OUTPUT_DIR, "candidate_cross_genome_conservation_summary.csv"))
safe_fwrite(family_cons, file.path(OUTPUT_DIR, "family_cross_genome_conservation_summary.csv"))
safe_fwrite(sensitivity_definitions, file.path(OUTPUT_DIR, "conservation_sensitivity_definitions.csv"))
safe_fwrite(candidate_sensitivity_summary, file.path(OUTPUT_DIR, "conservation_sensitivity_candidate_summary.csv"))
safe_fwrite(family_sensitivity_summary, file.path(OUTPUT_DIR, "conservation_sensitivity_family_summary.csv"))
safe_fwrite(family_conservation_class_summary, file.path(OUTPUT_DIR, "family_conservation_class_summary.csv"))
safe_fwrite(alignment_selection, file.path(OUTPUT_DIR, "alignment_family_selection.csv"))
safe_fwrite(alignment_sequence_manifest, file.path(OUTPUT_DIR, "alignment_sequence_manifest.csv"))
safe_fwrite(alignment_sequence_manifest_long, file.path(OUTPUT_DIR, "alignment_sequence_manifest_long.csv"))
safe_fwrite(msa_alignment_metrics_by_family, file.path(OUTPUT_DIR, "msa_alignment_metrics_by_family.csv"))
safe_fwrite(hairpin_alignment_sequence_manifest, file.path(OUTPUT_DIR, "hairpin_window_alignment_sequence_manifest.csv"))
safe_fwrite(hairpin_alignment_sequence_manifest_long, file.path(OUTPUT_DIR, "hairpin_window_alignment_sequence_manifest_long.csv"))
safe_fwrite(hairpin_window_msa_alignment_metrics_by_family, file.path(OUTPUT_DIR, "hairpin_window_msa_alignment_metrics_by_family.csv"))
safe_fwrite(family_conservation_alignment_summary, file.path(OUTPUT_DIR, "family_conservation_alignment_summary.csv"))
safe_fwrite(top_conserved_families_for_manual_review, file.path(OUTPUT_DIR, "top_conserved_families_for_manual_review.csv"))
safe_fwrite(top_conserved_candidates_for_manual_review, file.path(OUTPUT_DIR, "top_conserved_candidates_for_manual_review.csv"))

# DuckDB output is useful for inspection but never allowed to crash the script.
duckdb_written <- FALSE
if (WRITE_DUCKDB && requireNamespace("DBI", quietly = TRUE) && requireNamespace("duckdb", quietly = TRUE)) {
  db_path <- file.path(OUTPUT_DIR, "conservation_alignment_tables.duckdb")
  con <- NULL
  try({
    con <- DBI::dbConnect(duckdb::duckdb(), dbdir = db_path, read_only = FALSE)
    safe_db_write(con, "run_config", run_config)
    safe_db_write(con, "direct_cross_genome_candidate_links", cross_links)
    safe_db_write(con, "candidate_cross_genome_conservation_summary", cand_cons)
    safe_db_write(con, "family_cross_genome_conservation_summary", family_cons)
    safe_db_write(con, "conservation_sensitivity_definitions", sensitivity_definitions)
    safe_db_write(con, "conservation_sensitivity_candidate_summary", candidate_sensitivity_summary)
    safe_db_write(con, "conservation_sensitivity_family_summary", family_sensitivity_summary)
    safe_db_write(con, "family_conservation_class_summary", family_conservation_class_summary)
    safe_db_write(con, "alignment_family_selection", alignment_selection)
    safe_db_write(con, "alignment_sequence_manifest", alignment_sequence_manifest)
    safe_db_write(con, "msa_alignment_metrics_by_family", msa_alignment_metrics_by_family)
    safe_db_write(con, "hairpin_window_msa_alignment_metrics_by_family", hairpin_window_msa_alignment_metrics_by_family)
    safe_db_write(con, "family_conservation_alignment_summary", family_conservation_alignment_summary)
    duckdb_written <- TRUE
  }, silent = TRUE)
  if (!is.null(con)) try(DBI::dbDisconnect(con, shutdown = TRUE), silent = TRUE)
}

RUN_ENDED <- Sys.time()
elapsed_seconds <- as.numeric(difftime(RUN_ENDED, RUN_STARTED, units = "secs"))

n_candidates <- nrow(cand_cons)
n_families <- nrow(family_cons)
n_candidates_direct_cross <- sum(cand_cons$has_direct_cross_genome_support, na.rm = TRUE)
n_candidates_strong_cross <- sum(cand_cons$has_strong_cross_genome_support, na.rm = TRUE)
n_families_direct_cross <- sum(family_cons$has_direct_cross_genome_support, na.rm = TRUE)
n_families_strong_cross <- sum(family_cons$has_strong_cross_genome_support, na.rm = TRUE)
n_selected_align <- sum(alignment_selection$selected_for_alignment, na.rm = TRUE)
n_msa_pass <- sum(msa_alignment_metrics_by_family$msa_status == "PASS", na.rm = TRUE)
n_hairpin_msa_pass <- sum(hairpin_window_msa_alignment_metrics_by_family$msa_status == "PASS", na.rm = TRUE)

report_lines <- c(
  "# Script 07 conservation + alignment report",
  "",
  paste0("Run started: ", RUN_STARTED),
  paste0("Run ended: ", RUN_ENDED),
  paste0("Elapsed seconds: ", round(elapsed_seconds, 2)),
  paste0("DuckDB written: ", duckdb_written),
  "",
  "## Potato-mode boundary",
  "",
  "Script 07 adds an honest conservation/alignment layer after within-genome repeat discovery and hairpin prioritization. It does not turn predicted hairpins into validated structures or mechanisms.",
  "",
  "## What was done and why",
  "",
  "Primary repeat families from Script 04 are within-genome repeat families. Therefore Script 07 asks whether these prioritized hairpin-repeat candidates have direct cross-genome BLAST support. It then writes alignment-ready FASTA files and, when R MSA packages are available, runs limited MSA on selected families only.",
  "",
  "## Candidate-level cross-genome support",
  "",
  paste0("Primary ranked candidates evaluated: ", n_candidates),
  paste0("Candidates with any direct cross-genome support: ", n_candidates_direct_cross),
  paste0("Candidates with strong direct cross-genome support: ", n_candidates_strong_cross),
  "",
  "## Family-level cross-genome support",
  "",
  paste0("Primary repeat families evaluated: ", n_families),
  paste0("Families with any direct cross-genome support: ", n_families_direct_cross),
  paste0("Families with strong direct cross-genome support: ", n_families_strong_cross),
  "",
  "## Alignment outputs",
  "",
  paste0("Families selected for alignment-ready FASTA/MSA: ", n_selected_align),
  paste0("Whole-repeat MSA PASS count: ", n_msa_pass),
  paste0("Hairpin-window MSA PASS count: ", n_hairpin_msa_pass),
  "",
  "## Main output files",
  "",
  "- direct_cross_genome_candidate_links.csv",
  "- candidate_cross_genome_conservation_summary.csv",
  "- family_cross_genome_conservation_summary.csv",
  "- conservation_sensitivity_candidate_summary.csv",
  "- conservation_sensitivity_family_summary.csv",
  "- alignment_family_selection.csv",
  "- alignment_sequence_manifest.csv",
  "- alignment_sequence_manifest_long.csv",
  "- msa_alignment_metrics_by_family.csv",
  "- hairpin_window_msa_alignment_metrics_by_family.csv",
  "- family_conservation_alignment_summary.csv",
  "- top_conserved_families_for_manual_review.csv",
  "- top_conserved_candidates_for_manual_review.csv",
  "",
  "## Manuscript-safe interpretation",
  "",
  "Use direct cross-genome support to describe candidate conservation. Do not describe within-genome repeat families as conserved across genomes unless this Script 07 layer supports that statement. MSA results are sequence-supporting summaries for prioritized candidate families, not experimental validation."
)
writeLines(report_lines, file.path(OUTPUT_DIR, "07_conservation_alignment_report.md"))

message("Script 07 complete.")
message("Output directory: ", OUTPUT_DIR)
message("Candidate direct cross support: ", n_candidates_direct_cross, " / ", n_candidates)
message("Family direct cross support: ", n_families_direct_cross, " / ", n_families)
message("Families selected for alignment: ", n_selected_align)
message("Whole-repeat MSA PASS: ", n_msa_pass)
message("Report: ", file.path(OUTPUT_DIR, "07_conservation_alignment_report.md"))
