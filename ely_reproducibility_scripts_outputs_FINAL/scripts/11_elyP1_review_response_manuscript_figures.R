# ==============================================================================
# Ely Paper 1 / Caulobacter repeat atlas
# Script 11: manuscript and supplement figures for reviewer-response analyses
# ------------------------------------------------------------------------------
# This script generates figures only from real outputs produced by Scripts 10A-10F.
# It does not create mockups or placeholder figures. Missing upstream outputs are
# recorded in a missing-input report and skipped.
# ==============================================================================
suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) stop("Install data.table")
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2")
})
library(data.table)
library(ggplot2)

SCRIPT_NAME <- "11_elyP1_review_response_manuscript_figures.R"
RUN_STARTED <- Sys.time()
PROJECT_DIR <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
OUTPUT_ROOT <- file.path(PROJECT_DIR, "outputs_elyP1_paper1_thesis")
OUT_DIR <- file.path(OUTPUT_ROOT, "11_review_response_manuscript_figures")
FIG_DIR <- file.path(OUT_DIR, "figures")
TABLE_DIR <- file.path(OUT_DIR, "figure_tables")
REPORT_DIR <- file.path(OUT_DIR, "reports")
for (d in c(OUT_DIR, FIG_DIR, TABLE_DIR, REPORT_DIR)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

find_file <- function(filename, roots = c(OUTPUT_ROOT, PROJECT_DIR, "/mnt/data")) {
  hits <- unique(c(file.path(roots, filename), list.files(roots, pattern = paste0("^", basename(filename), "$"), recursive = TRUE, full.names = TRUE)))
  hits <- hits[file.exists(hits)]
  if (!length(hits)) return(NA_character_)
  normalizePath(hits[[1]], winslash = "/", mustWork = TRUE)
}
read_optional <- function(path) {
  if (is.na(path) || !file.exists(path)) return(data.table())
  tryCatch(fread(path, showProgress = FALSE), error = function(e) data.table())
}
write_table <- function(dt, filename) fwrite(dt, file.path(TABLE_DIR, filename))
clean_label <- function(x) gsub("_", " ", as.character(x))

fig_manifest <- data.table()
missing_inputs <- data.table()
add_missing <- function(analysis, expected_file) {
  missing_inputs <<- rbind(missing_inputs, data.table(analysis = analysis, expected_file = expected_file), fill = TRUE)
}
save_plot <- function(p, figure_id, title, source_file, width = 8, height = 5) {
  png_path <- file.path(FIG_DIR, paste0(figure_id, ".png"))
  pdf_path <- file.path(FIG_DIR, paste0(figure_id, ".pdf"))
  ggsave(png_path, p, width = width, height = height, dpi = 320, bg = "white")
  ggsave(pdf_path, p, width = width, height = height, bg = "white")
  fig_manifest <<- rbind(fig_manifest, data.table(
    figure_id = figure_id,
    title = title,
    png_path = normalizePath(png_path, winslash = "/", mustWork = TRUE),
    pdf_path = normalizePath(pdf_path, winslash = "/", mustWork = TRUE),
    source_file = source_file
  ), fill = TRUE)
}
base_theme <- function() {
  theme_bw(base_size = 11) + theme(
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 35, hjust = 1),
    panel.grid.minor = element_blank()
  )
}

# ---- Figure 6A: compositional null calibration -------------------------------
f10a <- find_file(file.path("10a_compositional_null_dinucleotide_shuffle", "tables", "observed_vs_dinucleotide_null_calibration.csv"))
d10a <- read_optional(f10a)
if (nrow(d10a)) {
  d10a <- d10a[!is.na(observed_count) & !is.na(null_mean)]
  d10a[, layer_label := clean_label(layer)]
  d10a[, null_low := pmax(0, null_mean - 1.96 * null_sd)]
  d10a[, null_high := null_mean + 1.96 * null_sd]
  write_table(d10a, "fig6A_compositional_null_plot_data.csv")
  p <- ggplot(d10a, aes(x = layer_label)) +
    geom_linerange(aes(ymin = null_low, ymax = null_high), linewidth = 4, alpha = 0.35) +
    geom_point(aes(y = null_mean), size = 3, shape = 21, fill = "white") +
    geom_point(aes(y = observed_count), size = 3) +
    coord_flip() +
    labs(title = "Observed atlas layers versus dinucleotide-shuffled background",
         x = NULL, y = "Candidate count",
         caption = "Thick interval: null mean ± 1.96 SD; filled point: observed count.") +
    base_theme()
  save_plot(p, "Fig6A_observed_vs_dinucleotide_null", "Observed versus dinucleotide-shuffled null counts", f10a, width = 8, height = 4.8)
} else add_missing("Fig6A compositional null", "10a ... observed_vs_dinucleotide_null_calibration.csv")

# ---- Figure 6B: proximity null calibration ----------------------------------
f10b <- find_file(file.path("10b_proximity_null_length_strand_matched", "tables", "observed_vs_proximity_null_calibration.csv"))
d10b <- read_optional(f10b)
if (nrow(d10b)) {
  d10b[, metric_label := clean_label(metric)]
  write_table(d10b, "fig6B_proximity_null_plot_data.csv")
  p <- ggplot(d10b, aes(x = metric_label)) +
    geom_linerange(aes(ymin = null_p025, ymax = null_p975), linewidth = 4, alpha = 0.35) +
    geom_point(aes(y = null_mean), size = 3, shape = 21, fill = "white") +
    geom_point(aes(y = observed_count), size = 3) +
    coord_flip() +
    labs(title = "Gene-boundary proximity versus length-matched random placement",
         x = NULL, y = "Candidate count",
         caption = "Thick interval: null 2.5th–97.5th percentile; filled point: observed count.") +
    base_theme()
  save_plot(p, "Fig6B_observed_vs_proximity_null", "Observed versus proximity null counts", f10b, width = 8, height = 4.8)
} else add_missing("Fig6B proximity null", "10b ... observed_vs_proximity_null_calibration.csv")

# ---- Figure 7: known-element recovery heatmap --------------------------------
f10c <- find_file(file.path("10c_known_element_recovery_benchmark", "tables", "known_element_recovery_by_class_and_window.csv"))
d10c <- read_optional(f10c)
if (nrow(d10c)) {
  d10c[, annotation_class := clean_label(annotation_class)]
  d10c[, recovery_window_bp := factor(recovery_window_bp, levels = sort(unique(recovery_window_bp)))]
  write_table(d10c, "fig7_known_element_recovery_plot_data.csv")
  p <- ggplot(d10c, aes(x = recovery_window_bp, y = annotation_class, fill = recovery_fraction)) +
    geom_tile() +
    geom_text(aes(label = paste0(n_recovered_known_elements, "/", n_known_elements)), size = 3) +
    labs(title = "Recovery of known Caulobacter annotations by atlas proximity window",
         x = "Recovery window (bp)", y = "Known annotation class", fill = "Recovery fraction",
         caption = "Text shows recovered/known elements. Low recovery can be expected for single-copy elements in a repeat-first atlas.") +
    base_theme() + theme(axis.text.x = element_text(angle = 0))
  save_plot(p, "Fig7_known_element_recovery_heatmap", "Known-element recovery heatmap", f10c, width = 8, height = max(4.5, 0.35 * uniqueN(d10c$annotation_class)))
} else add_missing("Fig7 known-element recovery", "10c ... known_element_recovery_by_class_and_window.csv")

# ---- Figure 8A: parameter sensitivity Jaccard summaries ----------------------
files_sens <- list(
  blast = find_file(file.path("10e_parameter_sensitivity_stability", "tables", "blast_threshold_sensitivity_summary.csv")),
  hairpin = find_file(file.path("10e_parameter_sensitivity_stability", "tables", "hairpin_filter_sensitivity_summary.csv")),
  proximity = find_file(file.path("10e_parameter_sensitivity_stability", "tables", "proximity_window_sensitivity_summary.csv"))
)
sens_list <- lapply(names(files_sens), function(nm) {
  dt <- read_optional(files_sens[[nm]])
  if (!nrow(dt) || !"jaccard_vs_default" %in% names(dt)) return(data.table())
  data.table(analysis_layer = nm, setting_id = as.character(dt$setting_id), jaccard_vs_default = as.numeric(dt$jaccard_vs_default))
})
dsens <- rbindlist(sens_list, fill = TRUE)
if (nrow(dsens)) {
  write_table(dsens, "fig8A_parameter_sensitivity_jaccard_plot_data.csv")
  p <- ggplot(dsens, aes(x = analysis_layer, y = jaccard_vs_default)) +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(width = 0.15, height = 0, alpha = 0.7) +
    ylim(0, 1) +
    labs(title = "Candidate-set stability under parameter perturbation",
         x = "Analysis layer", y = "Jaccard overlap versus default setting") +
    base_theme() + theme(axis.text.x = element_text(angle = 0))
  save_plot(p, "Fig8A_parameter_sensitivity_jaccard", "Parameter sensitivity Jaccard overlap", paste(files_sens, collapse = ";"), width = 7, height = 4.5)
} else add_missing("Fig8A parameter sensitivity", "10e sensitivity summary CSVs")

# ---- Figure 8B: family rank stability under quality-weight perturbation -------
f_rank <- find_file(file.path("10e_parameter_sensitivity_stability", "tables", "family_quality_weight_rank_stability_summary.csv"))
drank <- read_optional(f_rank)
if (nrow(drank)) {
  write_table(drank, "fig8B_family_rank_stability_plot_data.csv")
  p <- ggplot(drank, aes(x = weight_set, y = spearman_vs_default)) +
    geom_col() +
    ylim(0, 1) +
    labs(title = "Family ranking stability under quality-index weight changes",
         x = "Weight setting", y = "Spearman rank correlation vs default") +
    base_theme()
  save_plot(p, "Fig8B_family_rank_weight_stability", "Family rank stability under quality-index weights", f_rank, width = 8, height = 4.5)
} else add_missing("Fig8B family rank stability", "10e ... family_quality_weight_rank_stability_summary.csv")

# ---- Figure 9: U-tract structural benchmark ---------------------------------
f10d <- find_file(file.path("10d_structural_benchmark_utract_rnafold", "tables", "utract_summary_by_available_tier.csv"))
d10d <- read_optional(f10d)
if (nrow(d10d)) {
  # Pick a useful grouping column.
  group_col <- intersect(c("structure_context_tier", "candidate_priority_tier", "candidate_structure_context_class", "candidate_tier_clean"), names(d10d))[1]
  if (is.na(group_col)) group_col <- "all_candidates"
  if (group_col == "all_candidates") d10d[, all_candidates := "all"]
  d10d[, group_label := clean_label(get(group_col))]
  write_table(d10d, "fig9_utract_summary_plot_data.csv")
  p <- ggplot(d10d, aes(x = group_label, y = fraction_utract_compatible)) +
    geom_col() +
    ylim(0, 1) +
    labs(title = "U-tract-compatible candidates by atlas class",
         x = NULL, y = "Fraction with downstream T/U-tract-compatible signal") +
    base_theme()
  save_plot(p, "Fig9_utract_compatibility_by_tier", "U-tract compatibility by atlas tier/class", f10d, width = 8, height = 4.5)
} else add_missing("Fig9 U-tract benchmark", "10d ... utract_summary_by_available_tier.csv")

# ---- Figure 10: synteny/context consistency QC -------------------------------
f10f <- find_file(file.path("10f_cross_genome_synteny_consistency_qc", "tables", "family_synteny_context_consistency_summary.csv"))
d10f <- read_optional(f10f)
if (nrow(d10f)) {
  dplot <- d10f[order(-fraction_any_flanking_context_concordant)][seq_len(min(.N, 25))]
  dplot[, family_id := factor(family_id, levels = rev(family_id))]
  write_table(dplot, "fig10_synteny_context_qc_top_families_plot_data.csv")
  p <- ggplot(dplot, aes(x = family_id, y = fraction_any_flanking_context_concordant)) +
    geom_col() +
    coord_flip() +
    ylim(0, 1) +
    labs(title = "Cross-genome links with concordant flanking-context evidence",
         x = "Family", y = "Fraction of links with any flanking-context concordance",
         caption = "Synteny/context consistency QC; not functional validation.") +
    base_theme()
  save_plot(p, "Fig10_synteny_context_consistency_top_families", "Synteny/context consistency QC by family", f10f, width = 8, height = 5.5)
} else add_missing("Fig10 synteny/context QC", "10f ... family_synteny_context_consistency_summary.csv")

# ---- Manifest/report ---------------------------------------------------------
fwrite(fig_manifest, file.path(OUT_DIR, "11_figure_manifest.csv"))
fwrite(missing_inputs, file.path(OUT_DIR, "11_missing_figure_inputs.csv"))
run_config <- data.table(
  parameter = c("script", "run_started", "project_dir", "output_dir", "n_figures_written", "n_missing_inputs"),
  value = as.character(c(SCRIPT_NAME, RUN_STARTED, PROJECT_DIR, OUT_DIR, nrow(fig_manifest), nrow(missing_inputs)))
)
fwrite(run_config, file.path(OUT_DIR, "11_run_config.csv"))

report_lines <- c(
  "# Script 11 reviewer-response figure report",
  "",
  paste0("Generated: ", Sys.time()),
  paste0("Figures written: ", nrow(fig_manifest)),
  paste0("Missing upstream figure inputs: ", nrow(missing_inputs)),
  "",
  "## Figure manifest",
  if (nrow(fig_manifest)) paste0("- ", fig_manifest$figure_id, ": ", fig_manifest$title) else "No figures written because upstream real analysis outputs were missing.",
  "",
  "## No-mockup rule",
  "This script skips figures when real upstream analysis tables are unavailable. It does not generate placeholders, cartoons, or synthetic values."
)
writeLines(report_lines, file.path(REPORT_DIR, "11_review_response_figure_report.md"))
message("Script 11 complete. Figures written: ", nrow(fig_manifest), ". Output: ", OUT_DIR)
