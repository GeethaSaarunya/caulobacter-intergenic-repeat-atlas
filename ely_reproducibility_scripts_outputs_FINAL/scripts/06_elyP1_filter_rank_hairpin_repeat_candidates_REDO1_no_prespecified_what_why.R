###############################################################################
# 06_elyP1_filter_rank_hairpin_repeat_candidates.R
#
# Paper 1_thesis / Ely Caulobacter project
#
# Purpose:
#   Filter, rank, and stress-test predicted hairpin-forming repeat candidates
#   from Script 05.
#
# Potato-mode boundary:
#   This script does NOT validate hairpin function.
#   This script does NOT prove recombination, regulation, or phage-host causality.
#   This script prioritizes computational candidates for manuscript tables and
#   future validation.
#
# Main inputs:
#   outputs_elyP1_paper1_thesis/05_hairpin_candidates/
#     - repeat_candidates_with_hairpin_flags.csv
#     - best_hairpin_per_repeat_candidate.csv
#     - hairpin_candidates_permissive.csv
#     - hairpin_candidates_stringent.csv
#     - hairpin_summary_by_repeat_family.csv
#     - hairpin_summary_by_genome.csv
#
# Main outputs:
#   outputs_elyP1_paper1_thesis/06_ranked_hairpin_repeats/
#     - ranked_hairpin_repeat_candidates_all.csv
#     - ranked_hairpin_repeat_candidates_tier1_2.csv
#     - ranked_hairpin_repeat_families.csv
#     - top_candidates_for_manual_review.csv
#     - top_families_for_manual_review.csv
#     - sensitivity_definitions.csv
#     - sensitivity_candidate_summary.csv
#     - sensitivity_family_summary.csv
#     - sensitivity_by_genome.csv
#     - sensitivity_overlap_matrix.csv
#     - 06_filter_rank_report.md
###############################################################################

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("Package 'data.table' is required. Install with install.packages('data.table').")
  }
})

library(data.table)

# -----------------------------------------------------------------------------
# 0. Working directory and paths
# -----------------------------------------------------------------------------

setwd("~/Desktop/Ely")

PROJECT_ROOT <- getwd()
OUTPUT_ROOT <- file.path(PROJECT_ROOT, "outputs_elyP1_paper1_thesis")
INPUT_DIR_04 <- file.path(OUTPUT_ROOT, "04_intergenic_repeats")
INPUT_DIR_05 <- file.path(OUTPUT_ROOT, "05_hairpin_candidates")
OUTPUT_DIR <- file.path(OUTPUT_ROOT, "06_ranked_hairpin_repeats")
LOG_DIR <- file.path(OUTPUT_ROOT, "logs")

for (d in c(OUTPUT_ROOT, OUTPUT_DIR, LOG_DIR)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

SCRIPT_NAME <- "06_elyP1_filter_rank_hairpin_repeat_candidates.R"
RUN_START <- Sys.time()

# -----------------------------------------------------------------------------
# 1. User-tunable parameters
# -----------------------------------------------------------------------------

as_int_env <- function(name, default) {
  x <- Sys.getenv(name, unset = NA_character_)
  if (is.na(x) || !nzchar(x)) return(as.integer(default))
  suppressWarnings(as.integer(x))
}

as_num_env <- function(name, default) {
  x <- Sys.getenv(name, unset = NA_character_)
  if (is.na(x) || !nzchar(x)) return(as.numeric(default))
  suppressWarnings(as.numeric(x))
}

TOP_N_CANDIDATES <- as_int_env("ELYP1_RANK_TOP_N_CANDIDATES", 100L)
TOP_N_FAMILIES <- as_int_env("ELYP1_RANK_TOP_N_FAMILIES", 50L)

# These thresholds are transparent post-scan prioritization filters.
# They were added because Script 05 produced a broad hairpin-positive signal;
# the goal is to separate stronger computational candidates from weaker ones,
# not to claim that the filters were planned before seeing the Script 05 results.
TIER1_MIN_STEM_BP <- as_int_env("ELYP1_TIER1_MIN_STEM_BP", 10L)
TIER1_MIN_ARM_IDENTITY <- as_num_env("ELYP1_TIER1_MIN_ARM_IDENTITY", 0.90)
TIER1_GC_MIN <- as_num_env("ELYP1_TIER1_GC_MIN", 0.35)
TIER1_GC_MAX <- as_num_env("ELYP1_TIER1_GC_MAX", 0.75)
TIER1_MIN_FAMILY_MEMBERS <- as_int_env("ELYP1_TIER1_MIN_FAMILY_MEMBERS", 3L)
TIER1_MIN_FAMILY_STRINGENT_FRACTION <- as_num_env("ELYP1_TIER1_MIN_FAMILY_STRINGENT_FRACTION", 0.50)

# -----------------------------------------------------------------------------
# 2. Helpers
# -----------------------------------------------------------------------------

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0L) y else x

safe_file <- function(...) {
  ff <- file.path(...)
  ff[file.exists(ff)][1]
}

safe_fread <- function(path, required = TRUE, name = basename(path), sep = "auto") {
  if (is.na(path) || !nzchar(path) || !file.exists(path)) {
    msg <- paste0("Input not found for ", name, ": ", path)
    if (required) stop(msg) else {
      warning(msg)
      return(data.table())
    }
  }
  if (sep == "auto") return(fread(path, showProgress = FALSE))
  fread(path, sep = sep, showProgress = FALSE)
}

as_logical_safe <- function(x) {
  if (is.logical(x)) return(x)
  if (is.numeric(x)) return(!is.na(x) & x != 0)
  y <- tolower(trimws(as.character(x)))
  y %in% c("true", "t", "1", "yes", "y")
}

as_numeric_safe <- function(x) suppressWarnings(as.numeric(x))
as_integer_safe <- function(x) suppressWarnings(as.integer(x))

ensure_col <- function(dt, col, value = NA) {
  if (!col %in% names(dt)) dt[, (col) := value]
  invisible(dt)
}

safe_fwrite <- function(dt, path) {
  if (is.null(dt)) dt <- data.table(.empty_placeholder = logical())
  if (!is.data.table(dt)) dt <- as.data.table(dt)
  if (ncol(dt) == 0L) dt <- data.table(.empty_placeholder = logical())
  fwrite(dt, path)
}

safe_db_write <- function(con, name, dt) {
  if (is.null(dt)) dt <- data.table(.empty_placeholder = logical())
  if (!is.data.table(dt)) dt <- as.data.table(dt)
  if (ncol(dt) == 0L) dt <- data.table(.empty_placeholder = logical())
  DBI::dbWriteTable(con, name, as.data.frame(dt), overwrite = TRUE)
}

scale01 <- function(x) {
  x <- as.numeric(x)
  if (all(is.na(x))) return(rep(0, length(x)))
  lo <- suppressWarnings(min(x, na.rm = TRUE))
  hi <- suppressWarnings(max(x, na.rm = TRUE))
  if (!is.finite(lo) || !is.finite(hi) || hi == lo) return(rep(0, length(x)))
  (x - lo) / (hi - lo)
}

bool_int <- function(x) as.integer(as_logical_safe(x))

# -----------------------------------------------------------------------------
# 3. Read Script 05 outputs
# -----------------------------------------------------------------------------

message("Reading Script 05 outputs...")

repeat_flags_path <- safe_file(INPUT_DIR_05, "repeat_candidates_with_hairpin_flags.csv")
best_hairpin_path <- safe_file(INPUT_DIR_05, "best_hairpin_per_repeat_candidate.csv")
raw_windows_path <- safe_file(INPUT_DIR_05, "hairpin_candidates_raw_top_windows.csv")
permissive_path <- safe_file(INPUT_DIR_05, "hairpin_candidates_permissive.csv")
stringent_path <- safe_file(INPUT_DIR_05, "hairpin_candidates_stringent.csv")
family05_path <- safe_file(INPUT_DIR_05, "hairpin_summary_by_repeat_family.csv")
genome05_path <- safe_file(INPUT_DIR_05, "hairpin_summary_by_genome.csv")
scan_config_path <- safe_file(INPUT_DIR_05, "hairpin_scan_config.csv")

repeat_flags <- safe_fread(repeat_flags_path, required = TRUE, name = "repeat_candidates_with_hairpin_flags.csv")
best_hairpin <- safe_fread(best_hairpin_path, required = FALSE, name = "best_hairpin_per_repeat_candidate.csv")
raw_windows <- safe_fread(raw_windows_path, required = FALSE, name = "hairpin_candidates_raw_top_windows.csv")
permissive_windows <- safe_fread(permissive_path, required = FALSE, name = "hairpin_candidates_permissive.csv")
stringent_windows <- safe_fread(stringent_path, required = FALSE, name = "hairpin_candidates_stringent.csv")
family05 <- safe_fread(family05_path, required = FALSE, name = "hairpin_summary_by_repeat_family.csv")
genome05 <- safe_fread(genome05_path, required = FALSE, name = "hairpin_summary_by_genome.csv")
scan_config <- safe_fread(scan_config_path, required = FALSE, name = "hairpin_scan_config.csv")

if (nrow(repeat_flags) == 0L) stop("repeat_candidates_with_hairpin_flags.csv has zero rows. Script 05 did not produce candidate flags.")
if (!"repeat_candidate_id" %in% names(repeat_flags)) stop("repeat_candidates_with_hairpin_flags.csv is missing repeat_candidate_id.")

# -----------------------------------------------------------------------------
# 4. Normalize identifiers and logical/numeric fields
# -----------------------------------------------------------------------------

# Script 04/05 naming changed during development. Normalize family ID safely.
if (!"repeat_family_id" %in% names(repeat_flags)) {
  if ("primary_repeat_family_id" %in% names(repeat_flags)) {
    repeat_flags[, repeat_family_id := as.character(primary_repeat_family_id)]
  } else {
    repeat_flags[, repeat_family_id := NA_character_]
  }
} else {
  repeat_flags[, repeat_family_id := as.character(repeat_family_id)]
  if ("primary_repeat_family_id" %in% names(repeat_flags)) {
    repeat_flags[is.na(repeat_family_id) | !nzchar(repeat_family_id), repeat_family_id := as.character(primary_repeat_family_id)]
  }
}

# Normalize best_hairpin family ID too; Script 05 older runs may have NA family IDs here.
if (nrow(best_hairpin) > 0L) {
  best_hairpin[, repeat_candidate_id := as.character(repeat_candidate_id)]
  if (!"repeat_family_id" %in% names(best_hairpin)) best_hairpin[, repeat_family_id := NA_character_]
  best_hairpin[, repeat_family_id := as.character(repeat_family_id)]
  family_map <- unique(repeat_flags[, .(repeat_candidate_id = as.character(repeat_candidate_id), repeat_family_id_from_flags = repeat_family_id)])
  best_hairpin <- merge(best_hairpin, family_map, by = "repeat_candidate_id", all.x = TRUE)
  best_hairpin[is.na(repeat_family_id) | !nzchar(repeat_family_id), repeat_family_id := repeat_family_id_from_flags]
  best_hairpin[, repeat_family_id_from_flags := NULL]
}

# Ensure expected columns exist in repeat_flags.
for (cc in c("genome_id", "intergenic_id", "repeat_support_class", "primary_repeat_candidate",
             "cross_genome_only_homolog_candidate", "scan_truncated", "scan_eligible",
             "any_raw_hairpin_window", "any_permissive_hairpin", "any_stringent_hairpin",
             "best_hairpin_candidate_id", "best_hairpin_score", "best_stem_bp", "best_loop_bp",
             "best_mismatches", "best_arm_identity", "best_stem_gc_fraction",
             "best_low_complexity_flag", "n_blast_partner_regions", "n_blast_partner_genomes",
             "n_within_genome_pairs", "n_cross_genome_pairs", "n_cross_genome_partner_genomes",
             "best_align_bp", "best_pident", "best_bitscore", "best_evalue",
             "repeat_sequence_bp", "intergenic_length_bp", "gc_fraction", "orientation_class",
             "upstream_product", "downstream_product")) {
  ensure_col(repeat_flags, cc, NA)
}

# Logical normalization.
for (cc in c("primary_repeat_candidate", "cross_genome_only_homolog_candidate", "scan_truncated",
             "scan_eligible", "any_raw_hairpin_window", "any_permissive_hairpin",
             "any_stringent_hairpin", "best_low_complexity_flag")) {
  repeat_flags[, (cc) := as_logical_safe(get(cc))]
}

# Numeric normalization.
for (cc in c("best_hairpin_score", "best_stem_bp", "best_loop_bp", "best_mismatches",
             "best_arm_identity", "best_stem_gc_fraction", "n_blast_partner_regions",
             "n_blast_partner_genomes", "n_within_genome_pairs", "n_cross_genome_pairs",
             "n_cross_genome_partner_genomes", "best_align_bp", "best_pident", "best_bitscore",
             "best_evalue", "repeat_sequence_bp", "intergenic_length_bp", "gc_fraction")) {
  repeat_flags[, (cc) := as_numeric_safe(get(cc))]
}

repeat_flags[, repeat_candidate_id := as.character(repeat_candidate_id)]
repeat_flags[, genome_id := as.character(genome_id)]
repeat_flags[, intergenic_id := as.character(intergenic_id)]
repeat_flags[, repeat_family_id := as.character(repeat_family_id)]

# -----------------------------------------------------------------------------
# 5. Candidate ranking features
# -----------------------------------------------------------------------------

message("Computing candidate-level ranking features...")

cand <- copy(repeat_flags)

# Evidence flags. These are filters, not biological validation.
cand[, sensitivity_permissive_any := any_permissive_hairpin]
cand[, sensitivity_stringent_any := any_stringent_hairpin]
cand[, sensitivity_perfect_stem := any_stringent_hairpin & !is.na(best_mismatches) & best_mismatches == 0]
cand[, sensitivity_long_stem_10bp := any_stringent_hairpin & !is.na(best_stem_bp) & best_stem_bp >= 10]
cand[, sensitivity_high_identity_90 := any_stringent_hairpin & !is.na(best_arm_identity) & best_arm_identity >= 0.90]
cand[, sensitivity_gc_guarded := any_stringent_hairpin & !is.na(best_stem_gc_fraction) & best_stem_gc_fraction >= TIER1_GC_MIN & best_stem_gc_fraction <= TIER1_GC_MAX]
cand[, sensitivity_non_low_complexity := any_stringent_hairpin & !best_low_complexity_flag]
cand[, sensitivity_non_truncated := any_stringent_hairpin & !scan_truncated]
cand[, sensitivity_high_confidence_combined :=
       any_stringent_hairpin &
       !scan_truncated &
       !best_low_complexity_flag &
       !is.na(best_stem_bp) & best_stem_bp >= TIER1_MIN_STEM_BP &
       !is.na(best_mismatches) & best_mismatches == 0 &
       !is.na(best_arm_identity) & best_arm_identity >= TIER1_MIN_ARM_IDENTITY &
       !is.na(best_stem_gc_fraction) & best_stem_gc_fraction >= TIER1_GC_MIN & best_stem_gc_fraction <= TIER1_GC_MAX]

# Structural score components.
cand[, score_stringent_bonus := 20 * bool_int(any_stringent_hairpin)]
cand[, score_permissive_bonus := 5 * bool_int(any_permissive_hairpin & !any_stringent_hairpin)]
cand[, score_hairpin_score := 20 * scale01(best_hairpin_score)]
cand[, score_stem := 15 * pmin(best_stem_bp %||% 0, 16) / 16]
cand[, score_arm_identity := 15 * pmax(pmin(best_arm_identity, 1), 0)]
cand[, score_mismatch := 10 * pmax(0, 1 - (best_mismatches / pmax(best_stem_bp, 1)))]
cand[, score_gc_guard := 5 * bool_int(!is.na(best_stem_gc_fraction) & best_stem_gc_fraction >= TIER1_GC_MIN & best_stem_gc_fraction <= TIER1_GC_MAX)]
cand[, penalty_low_complexity := -15 * bool_int(best_low_complexity_flag)]
cand[, penalty_truncated := -8 * bool_int(scan_truncated)]

# Repeat-support score components. Cross-genome support is supportive context,
# not the primary repeat definition.
cand[, score_within_pairs := 10 * scale01(log1p(pmax(n_within_genome_pairs, 0)))]
cand[, score_partner_regions := 8 * scale01(log1p(pmax(n_blast_partner_regions, 0)))]
cand[, score_blast_strength := 7 * scale01(best_bitscore)]
cand[, score_cross_context := 5 * scale01(pmax(n_cross_genome_partner_genomes, 0))]

# Family-level support calculated from the candidates themselves.
family_support <- cand[, .(
  family_n_candidates = as.integer(.N),
  family_n_genomes = as.integer(uniqueN(genome_id)),
  family_n_scan_truncated = as.integer(sum(scan_truncated, na.rm = TRUE)),
  family_n_permissive = as.integer(sum(any_permissive_hairpin, na.rm = TRUE)),
  family_n_stringent = as.integer(sum(any_stringent_hairpin, na.rm = TRUE)),
  family_n_high_confidence = as.integer(sum(sensitivity_high_confidence_combined, na.rm = TRUE)),
  family_pct_stringent = as.numeric(mean(any_stringent_hairpin, na.rm = TRUE)),
  family_pct_permissive = as.numeric(mean(any_permissive_hairpin, na.rm = TRUE)),
  family_best_hairpin_score = as.numeric(max(best_hairpin_score, na.rm = TRUE)),
  family_max_stem_bp = as.numeric(max(best_stem_bp, na.rm = TRUE)),
  family_min_mismatches = as.numeric(min(best_mismatches, na.rm = TRUE)),
  family_median_arm_identity = as.numeric(median(best_arm_identity, na.rm = TRUE)),
  family_max_cross_genome_partner_genomes = as.numeric(max(n_cross_genome_partner_genomes, na.rm = TRUE))
), by = repeat_family_id]

# Replace non-finite family stats produced by all-NA groups.
num_cols_family <- names(family_support)[vapply(family_support, is.numeric, logical(1))]
for (cc in num_cols_family) family_support[!is.finite(get(cc)), (cc) := NA_real_]

cand <- merge(cand, family_support, by = "repeat_family_id", all.x = TRUE)

cand[, score_family_size := 5 * scale01(log1p(pmax(family_n_candidates, 0)))]
cand[, score_family_stringent := 8 * pmax(pmin(family_pct_stringent, 1), 0)]
cand[, score_family_high_conf := 5 * scale01(log1p(pmax(family_n_high_confidence, 0)))]

cand[, candidate_priority_score := as.numeric(
  score_stringent_bonus + score_permissive_bonus + score_hairpin_score +
    score_stem + score_arm_identity + score_mismatch + score_gc_guard +
    score_within_pairs + score_partner_regions + score_blast_strength +
    score_cross_context + score_family_size + score_family_stringent +
    score_family_high_conf + penalty_low_complexity + penalty_truncated
)]

# Priority tiers: these are follow-up priorities, not validation labels.
cand[, candidate_priority_tier := fifelse(
  sensitivity_high_confidence_combined &
    !is.na(family_n_candidates) & family_n_candidates >= TIER1_MIN_FAMILY_MEMBERS &
    !is.na(family_pct_stringent) & family_pct_stringent >= TIER1_MIN_FAMILY_STRINGENT_FRACTION,
  "Tier_1_high_confidence_predicted_hairpin_repeat",
  fifelse(
    any_stringent_hairpin & !best_low_complexity_flag & !scan_truncated &
      !is.na(best_stem_bp) & best_stem_bp >= 8 &
      !is.na(best_arm_identity) & best_arm_identity >= 0.875 &
      !is.na(best_mismatches) & best_mismatches <= 1,
    "Tier_2_stringent_predicted_hairpin_repeat",
    fifelse(
      any_permissive_hairpin,
      "Tier_3_permissive_predicted_hairpin_repeat",
      "Tier_4_no_predicted_hairpin_or_low_confidence"
    )
  )
)]

setorder(cand, candidate_priority_tier, -candidate_priority_score, -best_hairpin_score, repeat_family_id, repeat_candidate_id)
cand[, candidate_rank_overall := seq_len(.N)]
cand[, candidate_rank_within_family := frank(-candidate_priority_score, ties.method = "first"), by = repeat_family_id]
cand[, candidate_rank_within_genome := frank(-candidate_priority_score, ties.method = "first"), by = genome_id]

# -----------------------------------------------------------------------------
# 6. Family ranking
# -----------------------------------------------------------------------------

message("Computing family-level ranking...")

family_rank <- cand[, .(
  n_primary_repeat_candidates = as.integer(.N),
  n_genomes = as.integer(uniqueN(genome_id)),
  genomes_present = paste(sort(unique(genome_id)), collapse = ";"),
  n_scan_truncated = as.integer(sum(scan_truncated, na.rm = TRUE)),
  n_permissive_candidates = as.integer(sum(any_permissive_hairpin, na.rm = TRUE)),
  n_stringent_candidates = as.integer(sum(any_stringent_hairpin, na.rm = TRUE)),
  n_high_confidence_candidates = as.integer(sum(sensitivity_high_confidence_combined, na.rm = TRUE)),
  pct_permissive_candidates = as.numeric(mean(any_permissive_hairpin, na.rm = TRUE)),
  pct_stringent_candidates = as.numeric(mean(any_stringent_hairpin, na.rm = TRUE)),
  pct_high_confidence_candidates = as.numeric(mean(sensitivity_high_confidence_combined, na.rm = TRUE)),
  best_candidate_priority_score = as.numeric(max(candidate_priority_score, na.rm = TRUE)),
  best_hairpin_score = as.numeric(max(best_hairpin_score, na.rm = TRUE)),
  max_stem_bp = as.numeric(max(best_stem_bp, na.rm = TRUE)),
  min_mismatches = as.numeric(min(best_mismatches, na.rm = TRUE)),
  median_arm_identity = as.numeric(median(best_arm_identity, na.rm = TRUE)),
  median_stem_gc_fraction = as.numeric(median(best_stem_gc_fraction, na.rm = TRUE)),
  max_within_genome_pairs = as.numeric(max(n_within_genome_pairs, na.rm = TRUE)),
  max_cross_genome_partner_genomes = as.numeric(max(n_cross_genome_partner_genomes, na.rm = TRUE)),
  top_repeat_candidate_id = repeat_candidate_id[which.max(candidate_priority_score)][1],
  top_genome_id = genome_id[which.max(candidate_priority_score)][1],
  top_intergenic_id = intergenic_id[which.max(candidate_priority_score)][1],
  top_candidate_tier = candidate_priority_tier[which.max(candidate_priority_score)][1]
), by = repeat_family_id]

num_cols_fr <- names(family_rank)[vapply(family_rank, is.numeric, logical(1))]
for (cc in num_cols_fr) family_rank[!is.finite(get(cc)), (cc) := NA_real_]

family_rank[, family_priority_score := as.numeric(
  30 * scale01(best_candidate_priority_score) +
    15 * scale01(log1p(pmax(n_primary_repeat_candidates, 0))) +
    20 * pmax(pmin(pct_stringent_candidates, 1), 0) +
    15 * scale01(log1p(pmax(n_high_confidence_candidates, 0))) +
    10 * scale01(max_within_genome_pairs) +
    5 * scale01(max_cross_genome_partner_genomes) -
    5 * scale01(n_scan_truncated)
)]

family_rank[, family_priority_tier := fifelse(
  n_high_confidence_candidates >= 1 & n_primary_repeat_candidates >= TIER1_MIN_FAMILY_MEMBERS & pct_stringent_candidates >= TIER1_MIN_FAMILY_STRINGENT_FRACTION,
  "Family_Tier_1_high_confidence",
  fifelse(
    n_stringent_candidates >= 1 & pct_stringent_candidates >= 0.25,
    "Family_Tier_2_stringent_supported",
    fifelse(n_permissive_candidates >= 1, "Family_Tier_3_permissive_supported", "Family_Tier_4_low_confidence")
  )
)]

setorder(family_rank, family_priority_tier, -family_priority_score, -best_hairpin_score, repeat_family_id)
family_rank[, family_rank_overall := seq_len(.N)]

# -----------------------------------------------------------------------------
# 7. Sensitivity analyses
# -----------------------------------------------------------------------------

message("Running sensitivity summaries...")

sensitivity_definitions <- data.table(
  sensitivity_id = c(
    "S01_permissive_any",
    "S02_stringent_any",
    "S03_perfect_stem",
    "S04_long_stem_10bp",
    "S05_high_identity_90",
    "S06_gc_guarded",
    "S07_non_low_complexity",
    "S08_non_truncated",
    "S09_high_confidence_combined",
    "S10_tier1_or_tier2"
  ),
  column_name = c(
    "sensitivity_permissive_any",
    "sensitivity_stringent_any",
    "sensitivity_perfect_stem",
    "sensitivity_long_stem_10bp",
    "sensitivity_high_identity_90",
    "sensitivity_gc_guarded",
    "sensitivity_non_low_complexity",
    "sensitivity_non_truncated",
    "sensitivity_high_confidence_combined",
    "sensitivity_tier1_or_tier2"
  ),
  interpretation = c(
    "At least one permissive predicted hairpin window.",
    "At least one stringent predicted hairpin window.",
    "Stringent predicted hairpin with zero stem mismatches.",
    "Stringent predicted hairpin with stem length at least 10 bp.",
    "Stringent predicted hairpin with arm identity at least 0.90.",
    "Stringent predicted hairpin with stem GC fraction inside the guard band.",
    "Stringent predicted hairpin not flagged as low-complexity.",
    "Stringent predicted hairpin in a sequence not truncated during fast scanning.",
    "Combined strict screen: stringent, non-truncated, non-low-complexity, stem >= 10 bp, zero mismatches, arm identity >= 0.90, GC guard band.",
    "Candidate lands in Tier 1 or Tier 2 priority classes."
  )
)

cand[, sensitivity_tier1_or_tier2 := candidate_priority_tier %in% c(
  "Tier_1_high_confidence_predicted_hairpin_repeat",
  "Tier_2_stringent_predicted_hairpin_repeat"
)]

sens_cols <- sensitivity_definitions$column_name
for (cc in sens_cols) ensure_col(cand, cc, FALSE)
for (cc in sens_cols) cand[, (cc) := as_logical_safe(get(cc))]

sensitivity_candidate_summary <- rbindlist(lapply(seq_len(nrow(sensitivity_definitions)), function(ii) {
  sid <- sensitivity_definitions$sensitivity_id[ii]
  col <- sensitivity_definitions$column_name[ii]
  data.table(
    sensitivity_id = sid,
    column_name = col,
    n_candidates_passing = as.integer(sum(cand[[col]], na.rm = TRUE)),
    n_candidates_total = as.integer(nrow(cand)),
    pct_candidates_passing = as.numeric(mean(cand[[col]], na.rm = TRUE)),
    n_genomes_with_passing_candidate = as.integer(uniqueN(cand[get(col) == TRUE, genome_id])),
    n_families_with_passing_candidate = as.integer(uniqueN(cand[get(col) == TRUE, repeat_family_id]))
  )
}), use.names = TRUE, fill = TRUE)

sensitivity_family_summary <- rbindlist(lapply(seq_len(nrow(sensitivity_definitions)), function(ii) {
  sid <- sensitivity_definitions$sensitivity_id[ii]
  col <- sensitivity_definitions$column_name[ii]
  fam <- cand[, .(family_pass = any(get(col), na.rm = TRUE)), by = repeat_family_id]
  data.table(
    sensitivity_id = sid,
    column_name = col,
    n_families_passing = as.integer(sum(fam$family_pass, na.rm = TRUE)),
    n_families_total = as.integer(nrow(fam)),
    pct_families_passing = as.numeric(mean(fam$family_pass, na.rm = TRUE))
  )
}), use.names = TRUE, fill = TRUE)

sensitivity_by_genome <- rbindlist(lapply(seq_len(nrow(sensitivity_definitions)), function(ii) {
  sid <- sensitivity_definitions$sensitivity_id[ii]
  col <- sensitivity_definitions$column_name[ii]
  cand[, .(
    sensitivity_id = sid,
    column_name = col,
    n_candidates_passing = as.integer(sum(get(col), na.rm = TRUE)),
    n_candidates_total = as.integer(.N),
    pct_candidates_passing = as.numeric(mean(get(col), na.rm = TRUE)),
    n_families_with_passing_candidate = as.integer(uniqueN(repeat_family_id[get(col) == TRUE]))
  ), by = genome_id]
}), use.names = TRUE, fill = TRUE)

# Pairwise overlap matrix across sensitivity filters.
overlap_list <- list()
kk <- 1L
for (aa in seq_along(sens_cols)) {
  for (bb in seq_along(sens_cols)) {
    ca <- sens_cols[aa]
    cb <- sens_cols[bb]
    n_a <- sum(cand[[ca]], na.rm = TRUE)
    n_b <- sum(cand[[cb]], na.rm = TRUE)
    n_ab <- sum(cand[[ca]] & cand[[cb]], na.rm = TRUE)
    overlap_list[[kk]] <- data.table(
      filter_a = sensitivity_definitions$sensitivity_id[aa],
      filter_b = sensitivity_definitions$sensitivity_id[bb],
      n_a = as.integer(n_a),
      n_b = as.integer(n_b),
      n_overlap = as.integer(n_ab),
      pct_of_a = as.numeric(ifelse(n_a > 0, n_ab / n_a, NA_real_)),
      pct_of_b = as.numeric(ifelse(n_b > 0, n_ab / n_b, NA_real_)),
      jaccard = as.numeric(ifelse((n_a + n_b - n_ab) > 0, n_ab / (n_a + n_b - n_ab), NA_real_))
    )
    kk <- kk + 1L
  }
}
sensitivity_overlap_matrix <- rbindlist(overlap_list, use.names = TRUE, fill = TRUE)

# -----------------------------------------------------------------------------
# 8. Tables for manual review and manuscript use
# -----------------------------------------------------------------------------

candidate_key_cols <- c(
  "candidate_rank_overall", "candidate_priority_tier", "candidate_priority_score",
  "repeat_candidate_id", "repeat_family_id", "genome_id", "intergenic_id",
  "repeat_support_class", "intergenic_length_bp", "repeat_sequence_bp",
  "scan_truncated", "any_permissive_hairpin", "any_stringent_hairpin",
  "sensitivity_high_confidence_combined", "best_hairpin_candidate_id",
  "best_hairpin_score", "best_stem_bp", "best_loop_bp", "best_mismatches",
  "best_arm_identity", "best_stem_gc_fraction", "best_low_complexity_flag",
  "n_within_genome_pairs", "n_blast_partner_regions", "n_cross_genome_partner_genomes",
  "family_n_candidates", "family_pct_stringent", "upstream_product", "downstream_product",
  "orientation_class", "sequence"
)

existing_candidate_key_cols <- intersect(candidate_key_cols, names(cand))
top_candidates_for_manual_review <- cand[order(candidate_rank_overall)][seq_len(min(TOP_N_CANDIDATES, .N)), ..existing_candidate_key_cols]
ranked_tier1_2 <- cand[candidate_priority_tier %in% c(
  "Tier_1_high_confidence_predicted_hairpin_repeat",
  "Tier_2_stringent_predicted_hairpin_repeat"
)]

family_key_cols <- c(
  "family_rank_overall", "family_priority_tier", "family_priority_score",
  "repeat_family_id", "n_primary_repeat_candidates", "n_genomes", "genomes_present",
  "n_scan_truncated", "n_permissive_candidates", "n_stringent_candidates",
  "n_high_confidence_candidates", "pct_stringent_candidates", "pct_high_confidence_candidates",
  "best_candidate_priority_score", "best_hairpin_score", "max_stem_bp", "min_mismatches",
  "median_arm_identity", "median_stem_gc_fraction", "max_within_genome_pairs",
  "max_cross_genome_partner_genomes", "top_repeat_candidate_id", "top_genome_id",
  "top_intergenic_id", "top_candidate_tier"
)
existing_family_key_cols <- intersect(family_key_cols, names(family_rank))
top_families_for_manual_review <- family_rank[order(family_rank_overall)][seq_len(min(TOP_N_FAMILIES, .N)), ..existing_family_key_cols]

priority_tier_summary <- cand[, .(
  n_candidates = as.integer(.N),
  pct_candidates = as.numeric(.N / nrow(cand)),
  n_families = as.integer(uniqueN(repeat_family_id)),
  n_genomes = as.integer(uniqueN(genome_id)),
  median_priority_score = as.numeric(median(candidate_priority_score, na.rm = TRUE)),
  median_best_hairpin_score = as.numeric(median(best_hairpin_score, na.rm = TRUE)),
  median_best_stem_bp = as.numeric(median(best_stem_bp, na.rm = TRUE)),
  pct_scan_truncated = as.numeric(mean(scan_truncated, na.rm = TRUE)),
  pct_low_complexity_best = as.numeric(mean(best_low_complexity_flag, na.rm = TRUE))
), by = candidate_priority_tier]
setorder(priority_tier_summary, candidate_priority_tier)

family_priority_tier_summary <- family_rank[, .(
  n_families = as.integer(.N),
  pct_families = as.numeric(.N / nrow(family_rank)),
  n_candidate_members = as.integer(sum(n_primary_repeat_candidates, na.rm = TRUE)),
  median_family_priority_score = as.numeric(median(family_priority_score, na.rm = TRUE)),
  median_pct_stringent = as.numeric(median(pct_stringent_candidates, na.rm = TRUE))
), by = family_priority_tier]
setorder(family_priority_tier_summary, family_priority_tier)

# -----------------------------------------------------------------------------
# 9. Output files
# -----------------------------------------------------------------------------

message("Writing Script 06 outputs...")

rank_config <- data.table(
  parameter = c(
    "TOP_N_CANDIDATES", "TOP_N_FAMILIES", "TIER1_MIN_STEM_BP",
    "TIER1_MIN_ARM_IDENTITY", "TIER1_GC_MIN", "TIER1_GC_MAX",
    "TIER1_MIN_FAMILY_MEMBERS", "TIER1_MIN_FAMILY_STRINGENT_FRACTION",
    "script_name", "run_start"
  ),
  value = as.character(c(
    TOP_N_CANDIDATES, TOP_N_FAMILIES, TIER1_MIN_STEM_BP,
    TIER1_MIN_ARM_IDENTITY, TIER1_GC_MIN, TIER1_GC_MAX,
    TIER1_MIN_FAMILY_MEMBERS, TIER1_MIN_FAMILY_STRINGENT_FRACTION,
    SCRIPT_NAME, as.character(RUN_START)
  ))
)

# Plain-language rationale: what was done and why.
analysis_rationale <- data.table(
  analysis_step = c(
    "Rank candidates",
    "Create priority tiers",
    "Rank repeat families",
    "Run sensitivity filters",
    "Keep top candidates for manual review",
    "Write DuckDB tables"
  ),
  what_was_done = c(
    "Each primary repeat candidate was scored using predicted hairpin strength, repeat support, family support, and artifact flags.",
    "Candidates were grouped into Tier 1 through Tier 4 based on increasingly strict computational evidence.",
    "Repeat families were summarized and ranked using their best candidate, number of members, stringent-hairpin fraction, and artifact flags.",
    "Candidate counts were recalculated under stricter hairpin and artifact filters.",
    "Top candidate and family tables were created for inspection and later figure/table selection.",
    "Ranked outputs were saved as CSV and, when available, DuckDB tables for fast querying."
  ),
  why_it_was_done = c(
    "Script 05 found hairpin-like windows in many repeat candidates, so a broad positive/negative label was not selective enough.",
    "The tiers make the computational evidence easier to review without implying experimental validation.",
    "Paper 1 needs family-level examples, not only thousands of row-level window calls.",
    "The high hairpin-positive rate could reflect true inverted-repeat architecture or sequence-composition effects; sensitivity checks show how robust the signal is.",
    "Manual review helps avoid overinterpreting low-complexity, truncated, or weakly supported examples.",
    "DuckDB is useful for exploring large ranked tables without repeatedly loading big CSV files."
  ),
  potato_addressed = c(
    "Not all predicted hairpins should be treated as equally meaningful.",
    "Priority is not validation.",
    "A giant candidate list is not a manuscript result unless it is organized.",
    "The signal may be threshold-dependent or artifact-inflated.",
    "Representative examples should be chosen from the strongest and cleanest candidates.",
    "Large output files need queryable storage, but DuckDB should not drive the biology."
  )
)

safe_fwrite(rank_config, file.path(OUTPUT_DIR, "06_rank_config.csv"))
safe_fwrite(analysis_rationale, file.path(OUTPUT_DIR, "analysis_rationale_what_was_done_why.csv"))
safe_fwrite(cand, file.path(OUTPUT_DIR, "ranked_hairpin_repeat_candidates_all.csv"))
safe_fwrite(ranked_tier1_2, file.path(OUTPUT_DIR, "ranked_hairpin_repeat_candidates_tier1_2.csv"))
safe_fwrite(family_rank, file.path(OUTPUT_DIR, "ranked_hairpin_repeat_families.csv"))
safe_fwrite(top_candidates_for_manual_review, file.path(OUTPUT_DIR, "top_candidates_for_manual_review.csv"))
safe_fwrite(top_families_for_manual_review, file.path(OUTPUT_DIR, "top_families_for_manual_review.csv"))
safe_fwrite(priority_tier_summary, file.path(OUTPUT_DIR, "priority_tier_summary.csv"))
safe_fwrite(family_priority_tier_summary, file.path(OUTPUT_DIR, "family_priority_tier_summary.csv"))
safe_fwrite(sensitivity_definitions, file.path(OUTPUT_DIR, "sensitivity_definitions.csv"))
safe_fwrite(sensitivity_candidate_summary, file.path(OUTPUT_DIR, "sensitivity_candidate_summary.csv"))
safe_fwrite(sensitivity_family_summary, file.path(OUTPUT_DIR, "sensitivity_family_summary.csv"))
safe_fwrite(sensitivity_by_genome, file.path(OUTPUT_DIR, "sensitivity_by_genome.csv"))
safe_fwrite(sensitivity_overlap_matrix, file.path(OUTPUT_DIR, "sensitivity_overlap_matrix.csv"))

# DuckDB is useful here for quickly querying ranked candidates/families.
duckdb_written <- FALSE
if (requireNamespace("duckdb", quietly = TRUE) && requireNamespace("DBI", quietly = TRUE)) {
  db_path <- file.path(OUTPUT_DIR, "ranked_hairpin_repeats.duckdb")
  con <- DBI::dbConnect(duckdb::duckdb(), dbdir = db_path)
  on.exit(try(DBI::dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)
  safe_db_write(con, "analysis_rationale_what_was_done_why", analysis_rationale)
  safe_db_write(con, "ranked_hairpin_repeat_candidates_all", cand)
  safe_db_write(con, "ranked_hairpin_repeat_candidates_tier1_2", ranked_tier1_2)
  safe_db_write(con, "ranked_hairpin_repeat_families", family_rank)
  safe_db_write(con, "top_candidates_for_manual_review", top_candidates_for_manual_review)
  safe_db_write(con, "top_families_for_manual_review", top_families_for_manual_review)
  safe_db_write(con, "priority_tier_summary", priority_tier_summary)
  safe_db_write(con, "family_priority_tier_summary", family_priority_tier_summary)
  safe_db_write(con, "sensitivity_candidate_summary", sensitivity_candidate_summary)
  safe_db_write(con, "sensitivity_family_summary", sensitivity_family_summary)
  safe_db_write(con, "sensitivity_by_genome", sensitivity_by_genome)
  safe_db_write(con, "sensitivity_overlap_matrix", sensitivity_overlap_matrix)
  duckdb_written <- TRUE
}

# -----------------------------------------------------------------------------
# 10. Markdown report
# -----------------------------------------------------------------------------

elapsed <- as.numeric(difftime(Sys.time(), RUN_START, units = "secs"))

n_total <- nrow(cand)
n_tier1 <- cand[candidate_priority_tier == "Tier_1_high_confidence_predicted_hairpin_repeat", .N]
n_tier2 <- cand[candidate_priority_tier == "Tier_2_stringent_predicted_hairpin_repeat", .N]
n_tier3 <- cand[candidate_priority_tier == "Tier_3_permissive_predicted_hairpin_repeat", .N]
n_tier4 <- cand[candidate_priority_tier == "Tier_4_no_predicted_hairpin_or_low_confidence", .N]

fam_tier1 <- family_rank[family_priority_tier == "Family_Tier_1_high_confidence", .N]
fam_tier2 <- family_rank[family_priority_tier == "Family_Tier_2_stringent_supported", .N]
fam_tier3 <- family_rank[family_priority_tier == "Family_Tier_3_permissive_supported", .N]
fam_tier4 <- family_rank[family_priority_tier == "Family_Tier_4_low_confidence", .N]

report_lines <- c(
  "# Script 06: Filter/rank predicted hairpin-repeat candidates",
  "",
  paste0("Run time: ", as.character(Sys.time())),
  paste0("Elapsed seconds: ", round(elapsed, 2)),
  paste0("DuckDB written: ", duckdb_written),
  "",
  "## Potato-mode boundary",
  "",
  "This script ranks computational candidates for follow-up. It does not validate structure, function, regulation, recombination, or phage-host causality.",
  "",
  "## What 'ranked' means here",
  "",
  "Ranked means sorted by a transparent post-scan priority score combining predicted hairpin strength, repeat support, family support, and artifact safeguards. This was done because Script 05 produced a very broad hairpin-positive signal, so we needed a cautious way to identify the strongest computational candidates for tables, figures, and manual review. A high rank means 'higher-priority computational candidate,' not 'validated biological mechanism.'",
  "",
  "## What was done and why",
  "",
  "Script 06 was added after Script 05 showed that predicted hairpin windows were common among primary repeat candidates.",
  "The goal is therefore not discovery of new repeats, but careful prioritization: which candidates look strongest, which survive stricter filters, and which are clean enough for manual review or manuscript examples.",
  "",
  "## Candidate priority tiers",
  "",
  paste0("Total primary repeat candidates evaluated: ", n_total),
  paste0("Tier 1 high-confidence predicted hairpin repeats: ", n_tier1),
  paste0("Tier 2 stringent predicted hairpin repeats: ", n_tier2),
  paste0("Tier 3 permissive predicted hairpin repeats: ", n_tier3),
  paste0("Tier 4 no predicted hairpin or low confidence: ", n_tier4),
  "",
  "## Family priority tiers",
  "",
  paste0("Total repeat families evaluated: ", nrow(family_rank)),
  paste0("Family Tier 1 high confidence: ", fam_tier1),
  paste0("Family Tier 2 stringent supported: ", fam_tier2),
  paste0("Family Tier 3 permissive supported: ", fam_tier3),
  paste0("Family Tier 4 low confidence: ", fam_tier4),
  "",
  "## Sensitivity analyses included",
  "",
  "Sensitivity analyses were added after the broad Script 05 signal to ask whether the candidate set still looks strong under stricter definitions: stringent-only, perfect stems, long stems, high arm identity, GC guard band, non-low-complexity, non-truncated, and combined high-confidence filters.",
  "",
  "## Main output files",
  "",
  "- analysis_rationale_what_was_done_why.csv",
  "- ranked_hairpin_repeat_candidates_all.csv",
  "- ranked_hairpin_repeat_candidates_tier1_2.csv",
  "- ranked_hairpin_repeat_families.csv",
  "- top_candidates_for_manual_review.csv",
  "- top_families_for_manual_review.csv",
  "- sensitivity_candidate_summary.csv",
  "- sensitivity_family_summary.csv",
  "- sensitivity_by_genome.csv",
  "- sensitivity_overlap_matrix.csv",
  "",
  "## Manuscript-safe interpretation",
  "",
  "The ranked outputs identify prioritized computational hairpin-forming repeat candidates. The sensitivity outputs show how strongly the candidate set depends on hairpin threshold choices and artifact guards."
)

writeLines(report_lines, file.path(OUTPUT_DIR, "06_filter_rank_report.md"))

message("Script 06 complete.")
message("Output directory: ", OUTPUT_DIR)
message("Candidate Tier 1: ", n_tier1)
message("Candidate Tier 2: ", n_tier2)
message("Family Tier 1: ", fam_tier1)
message("Report: ", file.path(OUTPUT_DIR, "06_filter_rank_report.md"))
