# ==============================================================================
# Ely Paper 1 / Caulobacter repeat atlas
# Script 10B: length- and orientation-aware proximity null model
# ------------------------------------------------------------------------------
# Reviewer potato addressed:
#   "In compact high-GC bacterial genomes, many candidates may fall near gene
#    boundaries by chance. Test whether 50 bp 3' and 100 bp 5' proximity counts
#    exceed expectation after preserving intergenic length and strand/orientation."
#
# What this script does with real data only:
#   1. Reads Script 08B candidate hairpin position/proximity table.
#   2. Uses each candidate's intergenic length and hairpin-window length.
#   3. Randomizes the hairpin window position inside the same intergenic region.
#   4. Preserves upstream/downstream strand class and candidate membership.
#   5. Recomputes terminator-compatible 50 bp, promoter-proximal 100 bp, and
#      local 250 bp counts for each permutation.
#   6. Outputs observed-vs-null enrichment, empirical p values, and figure-ready
#      summary tables.
# ==============================================================================
suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) stop("Install data.table")
})
library(data.table)

SCRIPT_NAME <- "10b_elyP1_proximity_null_length_strand_matched.R"
RUN_STARTED <- Sys.time()
PROJECT_DIR <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
OUTPUT_ROOT <- file.path(PROJECT_DIR, "outputs_elyP1_paper1_thesis")
OUT_DIR <- file.path(OUTPUT_ROOT, "10b_proximity_null_length_strand_matched")
TABLE_DIR <- file.path(OUT_DIR, "tables")
REPORT_DIR <- file.path(OUT_DIR, "reports")
for (d in c(OUT_DIR, TABLE_DIR, REPORT_DIR)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

get_env_int <- function(x, default) {
  y <- Sys.getenv(x, unset = NA_character_)
  if (is.na(y) || !nzchar(y)) return(default)
  out <- suppressWarnings(as.integer(y)); if (is.na(out)) default else out
}
N_PERM <- get_env_int("ELYP1_PROX_NULL_N_PERM", 10000L)
SET_SEED <- get_env_int("ELYP1_PROX_NULL_SEED", 20260602L)
WINDOW_3P <- get_env_int("ELYP1_PROX_3P_BP", 50L)
WINDOW_5P <- get_env_int("ELYP1_PROX_5P_BP", 100L)
WINDOW_LOCAL <- get_env_int("ELYP1_PROX_LOCAL_BP", 250L)

find_file <- function(filename, roots = c(OUTPUT_ROOT, PROJECT_DIR, "/mnt/data")) {
  hits <- unique(c(file.path(roots, filename), list.files(roots, pattern = paste0("^", basename(filename), "$"), recursive = TRUE, full.names = TRUE)))
  hits <- hits[file.exists(hits)]
  if (!length(hits)) return(NA_character_)
  normalizePath(hits[[1]], winslash = "/", mustWork = TRUE)
}
write_table <- function(dt, filename) data.table::fwrite(dt, file.path(TABLE_DIR, filename))
num <- function(x) suppressWarnings(as.numeric(x))

candidate_path <- find_file(file.path("08b_context_proximity_narrowing", "tables", "candidate_hairpin_position_proximity_bands.csv"))
if (is.na(candidate_path)) stop("Cannot find Script 08B candidate_hairpin_position_proximity_bands.csv. Run Script 08B first.")
cand <- fread(candidate_path, showProgress = FALSE)
required <- c("repeat_candidate_id", "intergenic_length_bp", "hairpin_start_in_repeat", "hairpin_end_in_repeat", "upstream_strand", "downstream_strand")
missing <- setdiff(required, names(cand))
if (length(missing)) stop("Missing required columns in candidate proximity table: ", paste(missing, collapse = ", "))

cand[, intergenic_length_bp := num(intergenic_length_bp)]
cand[, hairpin_start_in_repeat := num(hairpin_start_in_repeat)]
cand[, hairpin_end_in_repeat := num(hairpin_end_in_repeat)]
cand[, hairpin_window_bp := pmax(1, hairpin_end_in_repeat - hairpin_start_in_repeat + 1)]
cand <- cand[!is.na(intergenic_length_bp) & !is.na(hairpin_window_bp) & intergenic_length_bp >= hairpin_window_bp]
if (!nrow(cand)) stop("No candidates with usable intergenic length and hairpin-window coordinates.")

classify_positions <- function(dt) {
  dt <- copy(dt)
  dt[, distance_hairpin_to_upstream_boundary_bp := pmax(0, hairpin_start_in_repeat - 1)]
  dt[, distance_hairpin_to_downstream_boundary_bp := pmax(0, intergenic_length_bp - hairpin_end_in_repeat)]
  dt[, nearest_flanking_boundary_bp := pmin(distance_hairpin_to_upstream_boundary_bp, distance_hairpin_to_downstream_boundary_bp)]
  dt[, terminator_compatible_50bp :=
       (upstream_strand == "+" & distance_hairpin_to_upstream_boundary_bp <= WINDOW_3P) |
       (downstream_strand == "-" & distance_hairpin_to_downstream_boundary_bp <= WINDOW_3P)]
  dt[is.na(terminator_compatible_50bp), terminator_compatible_50bp := FALSE]
  dt[, promoter_proximal_compatible_100bp :=
       (downstream_strand == "+" & distance_hairpin_to_downstream_boundary_bp <= WINDOW_5P) |
       (upstream_strand == "-" & distance_hairpin_to_upstream_boundary_bp <= WINDOW_5P)]
  dt[is.na(promoter_proximal_compatible_100bp), promoter_proximal_compatible_100bp := FALSE]
  dt[, local_intergenic_neighborhood_250bp := nearest_flanking_boundary_bp <= WINDOW_LOCAL]
  dt[is.na(local_intergenic_neighborhood_250bp), local_intergenic_neighborhood_250bp := FALSE]
  dt
}

obs_classified <- classify_positions(cand)
observed <- obs_classified[, .(
  n_candidates = .N,
  n_terminator_compatible_50bp = sum(terminator_compatible_50bp, na.rm = TRUE),
  n_promoter_proximal_compatible_100bp = sum(promoter_proximal_compatible_100bp, na.rm = TRUE),
  n_local_intergenic_neighborhood_250bp = sum(local_intergenic_neighborhood_250bp, na.rm = TRUE)
)]
write_table(observed, "observed_proximity_counts.csv")
write_table(obs_classified, "observed_candidate_proximity_reclassified.csv")

set.seed(SET_SEED)
perm_summary <- vector("list", N_PERM)
for (pp in seq_len(N_PERM)) {
  if (pp %% 500L == 0L) message("Permutation ", pp, "/", N_PERM)
  tmp <- copy(cand)
  max_start <- pmax(1L, as.integer(floor(tmp$intergenic_length_bp - tmp$hairpin_window_bp + 1L)))
  tmp[, random_start := mapply(function(mx) sample.int(mx, 1L), max_start)]
  tmp[, hairpin_start_in_repeat := random_start]
  tmp[, hairpin_end_in_repeat := random_start + hairpin_window_bp - 1]
  tmp <- classify_positions(tmp)
  perm_summary[[pp]] <- tmp[, .(
    permutation = pp,
    n_candidates = .N,
    n_terminator_compatible_50bp = sum(terminator_compatible_50bp, na.rm = TRUE),
    n_promoter_proximal_compatible_100bp = sum(promoter_proximal_compatible_100bp, na.rm = TRUE),
    n_local_intergenic_neighborhood_250bp = sum(local_intergenic_neighborhood_250bp, na.rm = TRUE)
  )]
}
perm_summary <- rbindlist(perm_summary)
write_table(perm_summary, "proximity_null_permutation_counts.csv")

metrics <- c("n_terminator_compatible_50bp", "n_promoter_proximal_compatible_100bp", "n_local_intergenic_neighborhood_250bp")
calib <- rbindlist(lapply(metrics, function(m) {
  obs <- observed[[m]][1]
  null <- perm_summary[[m]]
  data.table(
    metric = m,
    observed_count = obs,
    null_mean = mean(null, na.rm = TRUE),
    null_sd = sd(null, na.rm = TRUE),
    null_median = median(null, na.rm = TRUE),
    null_p025 = as.numeric(quantile(null, 0.025, na.rm = TRUE)),
    null_p975 = as.numeric(quantile(null, 0.975, na.rm = TRUE)),
    enrichment_vs_null_mean = obs / mean(null, na.rm = TRUE),
    empirical_p_upper = (sum(null >= obs, na.rm = TRUE) + 1) / (sum(!is.na(null)) + 1),
    empirical_p_lower = (sum(null <= obs, na.rm = TRUE) + 1) / (sum(!is.na(null)) + 1),
    z_score = (obs - mean(null, na.rm = TRUE)) / sd(null, na.rm = TRUE)
  )
}))
write_table(calib, "observed_vs_proximity_null_calibration.csv")

# Stratified optional summaries by genome and orientation, for supplement.
strata_cols <- intersect(c("genome_id", "upstream_strand", "downstream_strand", "candidate_tier_clean"), names(obs_classified))
if (length(strata_cols)) {
  strat <- obs_classified[, .(
    n_candidates = .N,
    n_terminator_compatible_50bp = sum(terminator_compatible_50bp, na.rm = TRUE),
    n_promoter_proximal_compatible_100bp = sum(promoter_proximal_compatible_100bp, na.rm = TRUE),
    n_local_intergenic_neighborhood_250bp = sum(local_intergenic_neighborhood_250bp, na.rm = TRUE)
  ), by = strata_cols]
  write_table(strat, "observed_proximity_counts_by_available_strata.csv")
}

run_config <- data.table(
  parameter = c("script", "run_started", "project_dir", "n_permutations", "seed", "window_3p", "window_5p", "window_local", "input_candidate_table"),
  value = as.character(c(SCRIPT_NAME, RUN_STARTED, PROJECT_DIR, N_PERM, SET_SEED, WINDOW_3P, WINDOW_5P, WINDOW_LOCAL, candidate_path))
)
write_table(run_config, "10b_run_config.csv")

report_lines <- c(
  "# Script 10B proximity null report",
  "",
  paste0("Generated: ", Sys.time()),
  paste0("Input: `", candidate_path, "`"),
  paste0("Permutations: ", N_PERM),
  "",
  "## Potato addressed",
  "This script tests whether observed gene-boundary proximity exceeds the expectation from random hairpin-window placement inside the same intergenic regions while preserving intergenic length and strand/orientation labels.",
  "",
  "## Key outputs",
  "- `observed_vs_proximity_null_calibration.csv`",
  "- `proximity_null_permutation_counts.csv`",
  "- `observed_candidate_proximity_reclassified.csv`",
  "",
  "## Claim boundary",
  "This analysis calibrates spatial enrichment. It does not validate promoters, terminators, transcript ends, or biological function."
)
writeLines(report_lines, file.path(REPORT_DIR, "10b_proximity_null_report.md"))
message("Script 10B complete. Outputs: ", OUT_DIR)
