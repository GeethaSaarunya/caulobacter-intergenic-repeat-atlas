# ==============================================================================
# Ely Paper 1 / Caulobacter repeat atlas
# Script 10D: structural benchmark layer: U-tract scan + optional RNAfold MFE Z
# ------------------------------------------------------------------------------
# Reviewer potato addressed:
#   "High-confidence hairpin labels are heuristic unless benchmarked with
#    terminator-associated features, thermodynamics, decoys, or alternative tools."
#
# What this script does with real data only:
#   1. Reads best hairpin windows from Script 05 and candidate/tier information.
#   2. Scans downstream sequence for U-tract/T-tract features compatible with
#      intrinsic-terminator hypotheses.
#   3. Optionally runs RNAfold if installed to estimate MFE for observed hairpin
#      windows and dinucleotide-shuffled decoys.
#   4. Reports U-tract enrichment by atlas tier and MFE Z-scores when available.
#
# Required for U-tract: Script 05 best_hairpin_per_repeat_candidate.csv and Script
# 03 intergenic sequences. RNAfold is optional and will be skipped if absent.
# ==============================================================================
suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) stop("Install data.table")
})
library(data.table)

SCRIPT_NAME <- "10d_elyP1_structural_benchmark_utract_optional_rnafold.R"
RUN_STARTED <- Sys.time()
PROJECT_DIR <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
OUTPUT_ROOT <- file.path(PROJECT_DIR, "outputs_elyP1_paper1_thesis")
OUT_DIR <- file.path(OUTPUT_ROOT, "10d_structural_benchmark_utract_rnafold")
TABLE_DIR <- file.path(OUT_DIR, "tables")
REPORT_DIR <- file.path(OUT_DIR, "reports")
RNAFOLD_DIR <- file.path(OUT_DIR, "rnafold_work")
for (d in c(OUT_DIR, TABLE_DIR, REPORT_DIR, RNAFOLD_DIR)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

get_env_int <- function(x, default) { y <- Sys.getenv(x, unset = NA_character_); if (!nzchar(y) || is.na(y)) default else as.integer(y) }
get_env_logical <- function(x, default) { y <- tolower(Sys.getenv(x, unset = NA_character_)); if (!nzchar(y) || is.na(y)) default else y %in% c("1","true","t","yes","y") }
N_DECOYS <- get_env_int("ELYP1_RNAFOLD_N_DECOYS", 100L)
SET_SEED <- get_env_int("ELYP1_RNAFOLD_SEED", 20260602L)
RUN_RNAFOLD <- get_env_logical("ELYP1_RUN_RNAFOLD", TRUE)
UTRACT_MIN_T <- get_env_int("ELYP1_UTRACT_MIN_T", 5L)
UTRACT_WINDOW_MIN <- get_env_int("ELYP1_UTRACT_WINDOW_MIN", 6L)
UTRACT_WINDOW_MAX <- get_env_int("ELYP1_UTRACT_WINDOW_MAX", 14L)
UTRACT_SCAN_DOWNSTREAM_BP <- get_env_int("ELYP1_UTRACT_SCAN_DOWNSTREAM_BP", 30L)
MAX_RNAFOLD_CANDIDATES <- get_env_int("ELYP1_RNAFOLD_MAX_CANDIDATES", 1000L)

find_file <- function(filename, roots = c(OUTPUT_ROOT, PROJECT_DIR, "/mnt/data")) {
  hits <- unique(c(file.path(roots, filename), list.files(roots, pattern = paste0("^", basename(filename), "$"), recursive = TRUE, full.names = TRUE)))
  hits <- hits[file.exists(hits)]
  if (!length(hits)) return(NA_character_)
  normalizePath(hits[[1]], winslash = "/", mustWork = TRUE)
}
write_table <- function(dt, filename) fwrite(dt, file.path(TABLE_DIR, filename))
num <- function(x) suppressWarnings(as.numeric(x))
sanitize_seq <- function(x) toupper(gsub("[^ACGT]", "N", as.character(x)))

revcomp_dna <- function(x) {
  chars <- strsplit(sanitize_seq(x), "", fixed = TRUE)[[1]]
  paste(rev(chartr("ACGTN", "TGCAN", chars)), collapse = "")
}

shuffle_dinuc_exact <- function(seq, max_attempts = 25L) {
  seq <- sanitize_seq(seq)
  chars <- strsplit(seq, "", fixed = TRUE)[[1]]
  n <- length(chars)
  if (n <= 2L || any(!chars %in% c("A","C","G","T"))) return(seq)
  from <- chars[-n]; to <- chars[-1]; start <- chars[1]
  for (attempt in seq_len(max_attempts)) {
    adj <- split(to, from); adj <- lapply(adj, sample, length)
    stack <- start; path <- character(0)
    while (length(stack) > 0L) {
      v <- stack[length(stack)]
      if (!is.null(adj[[v]]) && length(adj[[v]]) > 0L) {
        nxt <- adj[[v]][length(adj[[v]])]
        adj[[v]] <- adj[[v]][-length(adj[[v]])]
        stack <- c(stack, nxt)
      } else { path <- c(path, v); stack <- stack[-length(stack)] }
    }
    out <- paste(rev(path), collapse = "")
    if (nchar(out) == n) return(out)
  }
  seq
}

count_max_t_run <- function(x) {
  chars <- strsplit(toupper(x), "", fixed = TRUE)[[1]]
  if (!length(chars)) return(0L)
  r <- rle(chars == "T")
  if (!any(r$values)) return(0L)
  max(r$lengths[r$values])
}
count_t_in_window <- function(x) sum(strsplit(toupper(x), "", fixed = TRUE)[[1]] == "T")

rnafold_exe <- function() {
  p <- Sys.which("RNAfold")
  if (nzchar(p)) return(unname(p))
  candidates <- c(Sys.getenv("ELYP1_RNAFOLD", unset = ""), file.path(PROJECT_DIR, "RNAfold"))
  candidates <- candidates[nzchar(candidates) & file.exists(candidates)]
  if (length(candidates)) normalizePath(candidates[[1]], winslash = "/", mustWork = TRUE) else NA_character_
}
run_rnafold_mfe <- function(seq, id = "seq") {
  exe <- rnafold_exe()
  if (is.na(exe)) return(NA_real_)
  fa <- file.path(RNAFOLD_DIR, paste0(id, ".fa"))
  out <- file.path(RNAFOLD_DIR, paste0(id, ".out"))
  writeLines(c(paste0(">", id), gsub("T", "U", sanitize_seq(seq))), fa)
  system2(exe, args = c("--noPS"), stdin = fa, stdout = out, stderr = TRUE)
  z <- readLines(out, warn = FALSE)
  mfe_line <- z[grepl("\\([[:space:]]*-?[0-9]+\\.?[0-9]*\\)", z)]
  if (!length(mfe_line)) return(NA_real_)
  val <- sub(".*\\(([[:space:]]*-?[0-9]+\\.?[0-9]*)\\).*", "\\1", mfe_line[1])
  suppressWarnings(as.numeric(trimws(val)))
}

# ---- Inputs ------------------------------------------------------------------
best_hp_path <- find_file(file.path("05_hairpin_candidates", "best_hairpin_per_repeat_candidate.csv"))
if (is.na(best_hp_path)) stop("Cannot find Script05 best_hairpin_per_repeat_candidate.csv.")
hp <- fread(best_hp_path, showProgress = FALSE)

intergenic_path <- find_file(file.path("03_intergenic", "intergenic_regions_all.csv"))
if (is.na(intergenic_path)) stop("Cannot find Script03 intergenic_regions_all.csv.")
ig <- fread(intergenic_path, showProgress = FALSE)
if (!"sequence" %in% names(ig)) stop("Script03 intergenic table must include sequence column.")
ig[, sequence := sanitize_seq(sequence)]

candidate_path <- find_file(file.path("09_structure_context_prioritization", "tables", "candidate_structure_context_prioritization_all.csv"))
if (is.na(candidate_path)) candidate_path <- find_file(file.path("06_ranked_hairpin_repeats", "ranked_hairpin_repeat_candidates_all.csv"))
cand <- if (!is.na(candidate_path)) fread(candidate_path, showProgress = FALSE) else data.table()

for (cc in c("repeat_candidate_id", "genome_id", "intergenic_id", "hairpin_start_in_repeat", "hairpin_end_in_repeat", "hairpin_window_sequence")) {
  if (!cc %in% names(hp)) hp[, (cc) := NA]
}
hp[, hairpin_start_in_repeat := num(hairpin_start_in_repeat)]
hp[, hairpin_end_in_repeat := num(hairpin_end_in_repeat)]

# Add full intergenic sequence for downstream T-tract scanning.
hp <- merge(hp, ig[, .(genome_id, intergenic_id, intergenic_sequence = sequence, intergenic_length_bp = nchar(sequence))], by = c("genome_id", "intergenic_id"), all.x = TRUE)
if (nrow(cand) && "repeat_candidate_id" %in% names(cand)) {
  keep_cols <- intersect(c("repeat_candidate_id", "structure_context_tier", "candidate_priority_tier", "candidate_structure_context_class", "candidate_tier_clean"), names(cand))
  hp <- merge(hp, unique(cand[, ..keep_cols]), by = "repeat_candidate_id", all.x = TRUE)
}

# ---- U-tract scan ------------------------------------------------------------
hp[, downstream_seq_after_hairpin := mapply(function(seq, end_pos) {
  if (is.na(seq) || is.na(end_pos)) return(NA_character_)
  substr(seq, as.integer(end_pos) + 1L, as.integer(end_pos) + UTRACT_SCAN_DOWNSTREAM_BP)
}, intergenic_sequence, hairpin_end_in_repeat)]
hp[, utract_test_window := mapply(function(seq, end_pos) {
  if (is.na(seq) || is.na(end_pos)) return(NA_character_)
  start <- as.integer(end_pos) + UTRACT_WINDOW_MIN
  stop <- as.integer(end_pos) + UTRACT_WINDOW_MAX
  substr(seq, start, stop)
}, intergenic_sequence, hairpin_end_in_repeat)]
hp[, downstream_T_count_window := vapply(utract_test_window, count_t_in_window, integer(1))]
hp[, downstream_max_T_run_30bp := vapply(downstream_seq_after_hairpin, count_max_t_run, integer(1))]
hp[, utract_compatible := downstream_T_count_window >= UTRACT_MIN_T | downstream_max_T_run_30bp >= UTRACT_MIN_T]
hp[is.na(utract_compatible), utract_compatible := FALSE]
write_table(hp, "candidate_hairpin_utract_scan_results.csv")

# Summary by tier/class.
by_cols <- intersect(c("structure_context_tier", "candidate_priority_tier", "candidate_structure_context_class", "candidate_tier_clean"), names(hp))
if (length(by_cols)) {
  utr_sum <- hp[, .(
    n_candidates = .N,
    n_utract_compatible = sum(utract_compatible, na.rm = TRUE),
    fraction_utract_compatible = mean(utract_compatible, na.rm = TRUE),
    median_downstream_T_count_window = median(downstream_T_count_window, na.rm = TRUE),
    median_downstream_max_T_run_30bp = median(downstream_max_T_run_30bp, na.rm = TRUE)
  ), by = by_cols]
} else {
  utr_sum <- hp[, .(
    n_candidates = .N,
    n_utract_compatible = sum(utract_compatible, na.rm = TRUE),
    fraction_utract_compatible = mean(utract_compatible, na.rm = TRUE),
    median_downstream_T_count_window = median(downstream_T_count_window, na.rm = TRUE),
    median_downstream_max_T_run_30bp = median(downstream_max_T_run_30bp, na.rm = TRUE)
  )]
}
write_table(utr_sum, "utract_summary_by_available_tier.csv")

# ---- Optional RNAfold MFE Z-score -------------------------------------------
RNAFOLD <- rnafold_exe()
rnafold_available <- RUN_RNAFOLD && !is.na(RNAFOLD)
rnafold_results <- data.table()
set.seed(SET_SEED)
if (rnafold_available) {
  hp_rna <- hp[!is.na(hairpin_window_sequence) & nzchar(hairpin_window_sequence)]
  if (nrow(hp_rna) > MAX_RNAFOLD_CANDIDATES) hp_rna <- hp_rna[seq_len(MAX_RNAFOLD_CANDIDATES)]
  res <- vector("list", nrow(hp_rna))
  for (i in seq_len(nrow(hp_rna))) {
    if (i %% 100L == 0L) message("RNAfold ", i, "/", nrow(hp_rna))
    seq_i <- sanitize_seq(hp_rna$hairpin_window_sequence[i])
    obs_mfe <- run_rnafold_mfe(seq_i, paste0("obs_", i))
    decoy_mfe <- vapply(seq_len(N_DECOYS), function(j) {
      run_rnafold_mfe(shuffle_dinuc_exact(seq_i), paste0("obs_", i, "_decoy_", j))
    }, numeric(1))
    res[[i]] <- data.table(
      repeat_candidate_id = hp_rna$repeat_candidate_id[i],
      observed_mfe = obs_mfe,
      decoy_mean_mfe = mean(decoy_mfe, na.rm = TRUE),
      decoy_sd_mfe = sd(decoy_mfe, na.rm = TRUE),
      mfe_z = (obs_mfe - mean(decoy_mfe, na.rm = TRUE)) / sd(decoy_mfe, na.rm = TRUE),
      empirical_p_more_stable = (sum(decoy_mfe <= obs_mfe, na.rm = TRUE) + 1) / (sum(!is.na(decoy_mfe)) + 1),
      n_decoys = sum(!is.na(decoy_mfe))
    )
  }
  rnafold_results <- rbindlist(res, fill = TRUE)
} else {
  message("RNAfold not available or disabled; writing U-tract results only.")
}
write_table(rnafold_results, "rnafold_mfe_zscore_results_optional.csv")

if (nrow(rnafold_results)) {
  hp2 <- merge(hp, rnafold_results, by = "repeat_candidate_id", all.x = TRUE)
  if (length(by_cols)) {
    mfe_sum <- hp2[, .(
      n_with_mfe = sum(!is.na(observed_mfe)),
      median_observed_mfe = median(observed_mfe, na.rm = TRUE),
      median_mfe_z = median(mfe_z, na.rm = TRUE),
      fraction_empirical_p_lt_0_05 = mean(empirical_p_more_stable < 0.05, na.rm = TRUE)
    ), by = by_cols]
  } else {
    mfe_sum <- hp2[, .(
      n_with_mfe = sum(!is.na(observed_mfe)),
      median_observed_mfe = median(observed_mfe, na.rm = TRUE),
      median_mfe_z = median(mfe_z, na.rm = TRUE),
      fraction_empirical_p_lt_0_05 = mean(empirical_p_more_stable < 0.05, na.rm = TRUE)
    )]
  }
  write_table(mfe_sum, "rnafold_mfe_summary_by_available_tier.csv")
}

run_config <- data.table(
  parameter = c("script", "run_started", "project_dir", "best_hairpin_file", "intergenic_file", "candidate_file", "utract_min_t", "utract_window_min", "utract_window_max", "utract_scan_downstream_bp", "run_rnafold", "rnafold_available", "rnafold_path", "n_decoys", "max_rnafold_candidates"),
  value = as.character(c(SCRIPT_NAME, RUN_STARTED, PROJECT_DIR, best_hp_path, intergenic_path, candidate_path, UTRACT_MIN_T, UTRACT_WINDOW_MIN, UTRACT_WINDOW_MAX, UTRACT_SCAN_DOWNSTREAM_BP, RUN_RNAFOLD, rnafold_available, RNAFOLD, N_DECOYS, MAX_RNAFOLD_CANDIDATES))
)
write_table(run_config, "10d_run_config.csv")

report_lines <- c(
  "# Script 10D structural benchmark report",
  "",
  paste0("Generated: ", Sys.time()),
  paste0("RNAfold available: ", rnafold_available),
  "",
  "## Potato addressed",
  "This script adds U-tract co-occurrence and optional RNAfold MFE Z-scores to distinguish geometric hairpin calls from stronger terminator-compatible structural candidates.",
  "",
  "## Key outputs",
  "- `candidate_hairpin_utract_scan_results.csv`",
  "- `utract_summary_by_available_tier.csv`",
  "- `rnafold_mfe_zscore_results_optional.csv` when RNAfold is available",
  "",
  "## Claim boundary",
  "U-tract and RNAfold support strengthen structural plausibility. They still do not validate in vivo folding, transcript termination, expression, or mechanism."
)
writeLines(report_lines, file.path(REPORT_DIR, "10d_structural_benchmark_report.md"))
message("Script 10D complete. Outputs: ", OUT_DIR)
