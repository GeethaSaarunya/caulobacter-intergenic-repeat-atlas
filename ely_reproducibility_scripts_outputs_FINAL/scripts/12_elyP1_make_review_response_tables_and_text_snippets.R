# ==============================================================================
# Ely Paper 1 / Caulobacter repeat atlas
# Script 12: manuscript-ready review-response tables and text snippets
# ------------------------------------------------------------------------------
# This script collects outputs from Scripts 10A-10F and writes:
#   - review_response_analysis_status.csv
#   - manuscript_results_insert_snippets.md
#   - supplementary_table_manifest.csv
# It uses only real completed analysis tables and marks missing analyses clearly.
# ==============================================================================
suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) stop("Install data.table")
})
library(data.table)

SCRIPT_NAME <- "12_elyP1_make_review_response_tables_and_text_snippets.R"
RUN_STARTED <- Sys.time()
PROJECT_DIR <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
OUTPUT_ROOT <- file.path(PROJECT_DIR, "outputs_elyP1_paper1_thesis")
OUT_DIR <- file.path(OUTPUT_ROOT, "12_review_response_tables_text")
TABLE_DIR <- file.path(OUT_DIR, "tables")
REPORT_DIR <- file.path(OUT_DIR, "reports")
for (d in c(OUT_DIR, TABLE_DIR, REPORT_DIR)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

find_file <- function(filename, roots = c(OUTPUT_ROOT, PROJECT_DIR, "/mnt/data")) {
  hits <- unique(c(file.path(roots, filename), list.files(roots, pattern = paste0("^", basename(filename), "$"), recursive = TRUE, full.names = TRUE)))
  hits <- hits[file.exists(hits)]
  if (!length(hits)) return(NA_character_)
  normalizePath(hits[[1]], winslash = "/", mustWork = TRUE)
}
read_optional <- function(path) if (!is.na(path) && file.exists(path)) fread(path, showProgress = FALSE) else data.table()
write_table <- function(dt, filename) fwrite(dt, file.path(TABLE_DIR, filename))
fmt <- function(x, digits = 2) ifelse(is.na(x), "[not computed]", format(round(as.numeric(x), digits), nsmall = digits, trim = TRUE))
fmt_int <- function(x) ifelse(is.na(x), "[not computed]", format(as.integer(round(as.numeric(x))), big.mark = ","))

files <- data.table(
  analysis = c(
    "10A compositional null",
    "10B proximity null",
    "10C known-element recovery",
    "10D U-tract/RNAfold structural benchmark",
    "10E parameter sensitivity",
    "10F synteny/context QC",
    "11 manuscript figures"
  ),
  expected_file = c(
    file.path("10a_compositional_null_dinucleotide_shuffle", "tables", "observed_vs_dinucleotide_null_calibration.csv"),
    file.path("10b_proximity_null_length_strand_matched", "tables", "observed_vs_proximity_null_calibration.csv"),
    file.path("10c_known_element_recovery_benchmark", "tables", "known_element_recovery_by_class_and_window.csv"),
    file.path("10d_structural_benchmark_utract_rnafold", "tables", "utract_summary_by_available_tier.csv"),
    file.path("10e_parameter_sensitivity_stability", "tables", "family_quality_weight_rank_stability_summary.csv"),
    file.path("10f_cross_genome_synteny_consistency_qc", "tables", "overall_synteny_context_consistency_summary.csv"),
    file.path("11_review_response_manuscript_figures", "11_figure_manifest.csv")
  )
)
files[, resolved_path := vapply(expected_file, find_file, character(1))]
files[, completed := !is.na(resolved_path) & file.exists(resolved_path)]
write_table(files, "review_response_analysis_status.csv")

# Supplementary table manifest.
supp <- files[, .(
  table_id = paste0("Supplementary Table R", seq_len(.N)),
  analysis,
  file = basename(expected_file),
  completed,
  resolved_path
)]
write_table(supp, "supplementary_review_response_table_manifest.csv")

# Manuscript snippets only for completed analyses.
lines <- c(
  "# Manuscript-ready results snippets for review-response analyses",
  "",
  "Use these only after checking the underlying tables. Bracketed text means the analysis is missing or incomplete.",
  ""
)

# 10A snippet.
d10a <- read_optional(files[analysis == "10A compositional null", resolved_path])
if (nrow(d10a)) {
  primary <- d10a[layer == "primary_recurrent_candidates"]
  stringent <- d10a[layer == "stringent_hairpin_candidates"]
  lines <- c(lines,
    "## Results insert: compositional null calibration",
    paste0("Compared with dinucleotide-preserving shuffled intergenic controls, primary recurrent-repeat candidates showed an observed count of ", fmt_int(primary$observed_count[1]),
           " versus a null mean of ", fmt(primary$null_mean[1]), " (enrichment ", fmt(primary$enrichment_vs_null_mean[1]),
           "-fold; empirical upper-tail p = ", fmt(primary$empirical_p_upper[1], 4), "). The stringent hairpin-compatible layer showed an observed count of ", fmt_int(stringent$observed_count[1]),
           " versus a null mean of ", fmt(stringent$null_mean[1]), " (enrichment ", fmt(stringent$enrichment_vs_null_mean[1]),
           "-fold; empirical upper-tail p = ", fmt(stringent$empirical_p_upper[1], 4), ")."),
    ""
  )
} else {
  lines <- c(lines, "## Results insert: compositional null calibration", "[Run Script 10A before inserting this paragraph.]", "")
}

# 10B snippet.
d10b <- read_optional(files[analysis == "10B proximity null", resolved_path])
if (nrow(d10b)) {
  t50 <- d10b[metric == "n_terminator_compatible_50bp"]
  p100 <- d10b[metric == "n_promoter_proximal_compatible_100bp"]
  lines <- c(lines,
    "## Results insert: proximity null calibration",
    paste0("Length- and orientation-aware random-placement controls calibrated the gene-boundary proximity results. The 50 bp 3′ boundary-compatible layer showed ", fmt_int(t50$observed_count[1]),
           " observed candidates versus a null mean of ", fmt(t50$null_mean[1]), " (enrichment ", fmt(t50$enrichment_vs_null_mean[1]),
           "-fold; empirical upper-tail p = ", fmt(t50$empirical_p_upper[1], 4), "). The 100 bp 5′ regulatory-proximal layer showed ", fmt_int(p100$observed_count[1]),
           " observed candidates versus a null mean of ", fmt(p100$null_mean[1]), " (enrichment ", fmt(p100$enrichment_vs_null_mean[1]),
           "-fold; empirical upper-tail p = ", fmt(p100$empirical_p_upper[1], 4), ")."),
    ""
  )
} else lines <- c(lines, "## Results insert: proximity null calibration", "[Run Script 10B before inserting this paragraph.]", "")

# 10C snippet.
d10c <- read_optional(files[analysis == "10C known-element recovery", resolved_path])
if (nrow(d10c)) {
  win100 <- d10c[recovery_window_bp == 100]
  if (nrow(win100)) {
    top <- win100[order(-recovery_fraction)][1]
    lines <- c(lines,
      "## Results insert: known-element recovery",
      paste0("Known-element recovery provided a first biological calibration of the atlas. At the 100 bp window, the highest-recovered annotation class was ", top$annotation_class[1],
             " with ", fmt_int(top$n_recovered_known_elements[1]), "/", fmt_int(top$n_known_elements[1]),
             " known elements recovered (", fmt(100 * top$recovery_fraction[1], 1), "%). Recovery varied by annotation class, consistent with the repeat-first design of the atlas."),
      ""
    )
  }
} else lines <- c(lines, "## Results insert: known-element recovery", "[Run Script 10C after adding real external known annotation files.]", "")

# 10E snippet.
d10e <- read_optional(files[analysis == "10E parameter sensitivity", resolved_path])
if (nrow(d10e)) {
  nondef <- d10e[weight_set != "default_0.50_0.25_0.25"]
  lines <- c(lines,
    "## Results insert: parameter sensitivity",
    paste0("Family quality rankings were evaluated under alternate quality-index weights. Across non-default weighting schemes, Spearman rank correlation versus the default ranking ranged from ", fmt(min(nondef$spearman_vs_default, na.rm = TRUE)),
           " to ", fmt(max(nondef$spearman_vs_default, na.rm = TRUE)), ", and top-10 Jaccard overlap ranged from ", fmt(min(nondef$top10_jaccard_vs_default, na.rm = TRUE)),
           " to ", fmt(max(nondef$top10_jaccard_vs_default, na.rm = TRUE)), "."),
    ""
  )
} else lines <- c(lines, "## Results insert: parameter sensitivity", "[Run Script 10E before inserting this paragraph.]", "")

# 10F snippet.
d10f <- read_optional(files[analysis == "10F synteny/context QC", resolved_path])
if (nrow(d10f)) {
  lines <- c(lines,
    "## Results insert: cross-genome synteny/context QC",
    paste0("Cross-genome sequence support was reinterpreted as a sequence-consistency QC layer and supplemented with flanking-context checks. Across ", fmt_int(d10f$n_cross_genome_links[1]),
           " cross-genome links, ", fmt_int(d10f$n_any_flanking_context_concordant[1]),
           " had at least one concordant flanking-context feature (", fmt(100 * d10f$fraction_any_flanking_context_concordant[1], 1), "%)."),
    ""
  )
} else lines <- c(lines, "## Results insert: cross-genome synteny/context QC", "[Run Script 10F before inserting this paragraph.]", "")

lines <- c(lines,
  "## Safe claim boundary sentence",
  "These analyses calibrate the atlas against compositional background, known annotation recovery, proximity expectation, and parameter stability. They strengthen the prioritization framework but do not validate RNA folding, transcription termination, promoter activity, recombination, or phage-host mechanisms.")
writeLines(lines, file.path(REPORT_DIR, "manuscript_results_insert_snippets.md"))

run_config <- data.table(parameter = c("script", "run_started", "project_dir", "output_dir"), value = as.character(c(SCRIPT_NAME, RUN_STARTED, PROJECT_DIR, OUT_DIR)))
write_table(run_config, "12_run_config.csv")
message("Script 12 complete. Outputs: ", OUT_DIR)
