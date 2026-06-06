#!/usr/bin/env Rscript

###############################################################################
# 07b_elyP1_conservation_alignment_figures_REDO7_regexfix_color_clustering_stable.R
#
# Paper 1_thesis / Ely Caulobacter project
#
# Purpose:
#   Generate PowerPoint-style, color-rich, color-blind-safe figures from Script 06 and
#   Script 07 outputs, including corrected fixed-scale hairpin facets:
#     - repeat-first workflow step diagrams
#     - conservation and sensitivity figures
#     - MSA QC figures
#     - representative predicted hairpin/stem-loop structure schematics
#
# Notes:
#   - This version keeps the REDO7 structure but makes a few housekeeping
#     presentation updates.
#   - Figure 6 is omitted because it added little beyond the other panels.
#   - Figure 8 uses shorter labels and fewer examples to avoid overlap.
#
# Run locally:
#   source("07b_elyP1_conservation_alignment_figures_REDO10_reviewed_layout_fix.R")
#
# Output folder:
#   ~/Desktop/Ely/outputs_elyP1_paper1_thesis/
#     07b_conservation_alignment_figures_REDO10_reviewed_layout_fix/
###############################################################################

rm(list = ls())

setwd("~/Desktop/Ely")

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
})

###############################################################################
# 0. Configuration
###############################################################################

PROJECT_DIR <- getwd()
OUTPUT_ROOT <- file.path(PROJECT_DIR, "outputs_elyP1_paper1_thesis")

OUT_DIR <- file.path(OUTPUT_ROOT, "07b_conservation_alignment_figures_REDO10_reviewed_layout_fix")
FIG_DIR <- file.path(OUT_DIR, "figures")
TABLE_DIR <- file.path(OUT_DIR, "figure_tables")
REPORT_DIR <- file.path(OUT_DIR, "reports")

for (d in c(OUT_DIR, FIG_DIR, TABLE_DIR, REPORT_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

TOP_N_FAMILIES <- as.integer(Sys.getenv("ELYP1_07B_TOP_N_FAMILIES", "30"))
TOP_N_HEATMAP  <- as.integer(Sys.getenv("ELYP1_07B_TOP_N_HEATMAP", "25"))
TOP_N_HAIRPINS <- as.integer(Sys.getenv("ELYP1_07B_N_HAIRPIN_SCHEMATICS", "6"))
PLOT_DPI <- as.integer(Sys.getenv("ELYP1_07B_DPI", "300"))

# 16:9 slide-friendly dimensions
SLIDE_W <- as.numeric(Sys.getenv("ELYP1_07B_SLIDE_W", "13.333"))
SLIDE_H <- as.numeric(Sys.getenv("ELYP1_07B_SLIDE_H", "7.5"))
RUN_CLUSTERING <- tolower(Sys.getenv("ELYP1_07B_RUN_NESTED_CLUSTERING", "true")) %in% c("true", "t", "1", "yes", "y")

# Okabe-Ito palette: color-blind-safe
OKABE <- c(
  black = "#000000",
  orange = "#E69F00",
  sky = "#56B4E9",
  green = "#009E73",
  yellow = "#F0E442",
  blue = "#0072B2",
  vermillion = "#D55E00",
  purple = "#CC79A7",
  grey = "#999999",
  lightgrey = "#E6E6E6",
  darkgrey = "#4D4D4D",
  white = "#FFFFFF"
)

# Color roles used across figures. Names are quoted deliberately so R never
# confuses labels such as "repeat" with reserved or object names.
ROLE <- c(
  "intergenic"   = OKABE[["sky"]],
  "repeat"       = OKABE[["blue"]],
  "hairpin"      = OKABE[["orange"]],
  "conservation" = OKABE[["green"]],
  "alignment"    = OKABE[["purple"]],
  "caution"      = OKABE[["vermillion"]],
  "secondary"    = OKABE[["yellow"]],
  "neutral"      = OKABE[["grey"]]
)

SUPPORT_COLORS <- c(
  "No direct cross-genome support" = "#BFD7EA",
  "Direct cross-genome support"    = OKABE[["green"]],
  "Strong cross-genome support"    = OKABE[["purple"]],
  "Not supported"                 = "#BFD7EA",
  "Supported"                     = OKABE[["green"]]
)

TIER_COLORS <- c(
  "Family Tier 1" = OKABE[["vermillion"]],
  "Family Tier 2" = OKABE[["orange"]],
  "Family Tier 3" = OKABE[["green"]],
  "Family Tier 4" = OKABE[["sky"]],
  "Candidate family" = OKABE[["purple"]],
  "Unassigned" = OKABE[["grey"]]
)

GRAD_CROSS <- c(OKABE[["sky"]], OKABE[["green"]], OKABE[["yellow"]], OKABE[["orange"]], OKABE[["vermillion"]])
GRAD_MSA   <- c(OKABE[["sky"]], OKABE[["green"]], OKABE[["yellow"]], OKABE[["purple"]])

###############################################################################
# 1. Helpers
###############################################################################

message2 <- function(...) message(paste0(...))

safe_num <- function(x, default = NA_real_) {
  y <- suppressWarnings(as.numeric(x))
  y[is.na(y)] <- default
  y
}

safe_int <- function(x, default = 0L) {
  y <- suppressWarnings(as.integer(x))
  y[is.na(y)] <- default
  y
}

safe_logical <- function(x) {
  if (is.logical(x)) return(x)
  tolower(as.character(x)) %in% c("true", "t", "1", "yes", "y")
}

pct_label <- function(x, digits = 0) {
  ifelse(is.na(x), "NA", paste0(round(100 * x, digits), "%"))
}

shorten <- function(x, n = 38) {
  x <- as.character(x)
  ifelse(nchar(x) > n, paste0(substr(x, 1, n - 1), "…"), x)
}

clean_label <- function(x) {
  x <- gsub("_", " ", as.character(x))
  x <- gsub("primary", "Primary", x)
  x <- gsub("cross genome", "cross-genome", x)
  x <- gsub("genome", "genome", x)
  x
}

normalize_family_tier <- function(x) {
  y <- as.character(x)
  y[is.na(y) | trimws(y) == ""] <- "Unassigned"
  y2 <- tolower(gsub("[_-]", " ", y))
  out <- ifelse(grepl("tier[[:space:]]*1|high confidence", y2), "Family Tier 1",
         ifelse(grepl("tier[[:space:]]*2|stringent", y2), "Family Tier 2",
         ifelse(grepl("tier[[:space:]]*3|permissive", y2), "Family Tier 3",
         ifelse(grepl("tier[[:space:]]*4|low", y2), "Family Tier 4", y))))
  out
}

find_file <- function(filename, search_roots = c(OUTPUT_ROOT, PROJECT_DIR, "/mnt/data")) {
  # direct common paths first
  direct <- c(
    file.path(OUTPUT_ROOT, filename),
    file.path(PROJECT_DIR, filename),
    file.path("/mnt/data", filename)
  )
  direct <- direct[file.exists(direct)]
  if (length(direct) > 0) return(normalizePath(direct[1], winslash = "/", mustWork = TRUE))
  
  for (root in search_roots) {
    if (!dir.exists(root)) next
    hits <- list.files(root, pattern = paste0("^", gsub("\\.", "\\\\.", filename), "$"),
                       recursive = TRUE, full.names = TRUE, ignore.case = FALSE)
    if (length(hits) > 0) return(normalizePath(hits[1], winslash = "/", mustWork = TRUE))
  }
  NA_character_
}

read_optional <- function(filename) {
  path <- find_file(filename)
  if (is.na(path) || !file.exists(path)) {
    message2("Optional file not found: ", filename)
    return(data.table())
  }
  message2("Reading: ", path)
  out <- tryCatch(fread(path), error = function(e) {
    message2("Could not read ", filename, ": ", e$message)
    data.table()
  })
  out
}

write_table <- function(dt, filename) {
  if (is.null(dt)) dt <- data.table()
  if (!is.data.table(dt)) dt <- as.data.table(dt)
  fwrite(dt, file.path(TABLE_DIR, filename))
}

ppt_theme <- function(base_size = 17) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", size = base_size + 5, color = OKABE["black"], margin = margin(b = 8)),
      plot.subtitle = element_text(size = base_size - 1, color = OKABE["darkgrey"], margin = margin(b = 12)),
      plot.caption = element_text(size = base_size - 5, color = OKABE["darkgrey"], hjust = 0, margin = margin(t = 12)),
      axis.title = element_text(face = "bold", color = OKABE["black"]),
      axis.text = element_text(color = OKABE["black"]),
      legend.position = "bottom",
      legend.title = element_text(face = "bold"),
      strip.text = element_text(face = "bold", color = OKABE["black"]),
      strip.background = element_rect(fill = "white", color = OKABE["lightgrey"])
    )
}

save_ppt_plot <- function(p, filename_base, width = SLIDE_W, height = SLIDE_H) {
  png_path <- file.path(FIG_DIR, paste0(filename_base, ".png"))
  pdf_path <- file.path(FIG_DIR, paste0(filename_base, ".pdf"))
  ggsave(png_path, p, width = width, height = height, dpi = PLOT_DPI, bg = "white")
  ggsave(pdf_path, p, width = width, height = height, bg = "white")
  data.table(figure = filename_base, png = png_path, pdf = pdf_path)
}

###############################################################################
# 2. Optional unzip of Script 07 package if user has only the zip
###############################################################################

zip_candidates <- c(
  file.path(PROJECT_DIR, "07_MSA_analyses.zip"),
  file.path("/mnt/data", "07_MSA_analyses.zip")
)
zip_candidates <- zip_candidates[file.exists(zip_candidates)]

if (length(zip_candidates) > 0) {
  unzip_dir <- file.path(OUT_DIR, "_auto_unzipped_07_MSA_analyses")
  if (!dir.exists(unzip_dir) || length(list.files(unzip_dir, recursive = TRUE)) == 0) {
    dir.create(unzip_dir, recursive = TRUE, showWarnings = FALSE)
    message2("Auto-unzipping Script 07 package to: ", unzip_dir)
    tryCatch(unzip(zip_candidates[1], exdir = unzip_dir), error = function(e) message2("Unzip skipped: ", e$message))
  }
}

###############################################################################
# 3. Read analysis outputs
###############################################################################

# Script 01-06/07 outputs used for figures
intergenic_summary <- read_optional("intergenic_summary_by_genome.csv")
repeat_summary_genome <- read_optional("repeat_candidate_summary_by_genome.csv")
ranked_candidates <- read_optional("ranked_hairpin_repeat_candidates_all.csv")
ranked_families <- read_optional("ranked_hairpin_repeat_families.csv")
priority_tier <- read_optional("priority_tier_summary.csv")
family_priority_tier <- read_optional("family_priority_tier_summary.csv")
sens_candidate <- read_optional("sensitivity_candidate_summary.csv")
sens_family <- read_optional("sensitivity_family_summary.csv")

hairpin_stringent <- read_optional("hairpin_candidates_stringent.csv")
hairpin_permissive <- read_optional("hairpin_candidates_permissive.csv")
best_hairpin <- read_optional("best_hairpin_per_repeat_candidate.csv")

candidate_cross <- read_optional("candidate_cross_genome_conservation_summary.csv")
family_cross <- read_optional("family_cross_genome_conservation_summary.csv")
family_class <- read_optional("family_conservation_class_summary.csv")
cons_sens_candidate <- read_optional("conservation_sensitivity_candidate_summary.csv")
cons_sens_family <- read_optional("conservation_sensitivity_family_summary.csv")
alignment_selection <- read_optional("alignment_family_selection.csv")
alignment_manifest <- read_optional("alignment_sequence_manifest.csv")
msa_whole <- read_optional("msa_alignment_metrics_by_family.csv")
msa_hairpin <- read_optional("hairpin_window_msa_alignment_metrics_by_family.csv")
top_conserved_families <- read_optional("top_conserved_families_for_manual_review.csv")
top_conserved_candidates <- read_optional("top_conserved_candidates_for_manual_review.csv")

# Some Script 07 zip names use alternative labels. Load if primary names absent.
if (nrow(cons_sens_candidate) == 0) cons_sens_candidate <- read_optional("conservation_sensitivity_candidate_summary.csv")
if (nrow(cons_sens_family) == 0) cons_sens_family <- read_optional("conservation_sensitivity_family_summary.csv")

# Normalize family-tier labels when present so color scales do not silently fall
# back to grey because of label variants.
for (nm in c("family_priority_tier", "top_candidate_tier", "conservation_support_class")) {
  if (nrow(ranked_families) > 0 && nm %in% names(ranked_families)) {
    ranked_families[, (nm) := normalize_family_tier(get(nm))]
  }
  if (nrow(top_conserved_families) > 0 && nm %in% names(top_conserved_families)) {
    top_conserved_families[, (nm) := normalize_family_tier(get(nm))]
  }
}

###############################################################################
# 4. Derived counts for workflow figures
###############################################################################

total_intergenic <- if (nrow(intergenic_summary) && "n_intergenic_regions" %in% names(intergenic_summary)) {
  sum(safe_num(intergenic_summary$n_intergenic_regions, 0), na.rm = TRUE)
} else NA_real_

primary_repeats <- if (nrow(ranked_candidates)) nrow(ranked_candidates) else NA_real_
primary_families <- if (nrow(ranked_families)) nrow(ranked_families) else if (nrow(family_cross)) nrow(family_cross) else NA_real_

stringent_candidates <- if (nrow(ranked_candidates) && "any_stringent_hairpin" %in% names(ranked_candidates)) {
  sum(safe_logical(ranked_candidates$any_stringent_hairpin), na.rm = TRUE)
} else if (nrow(priority_tier) && "n_candidates" %in% names(priority_tier)) {
  sum(priority_tier[grepl("Tier_1|Tier_2", candidate_priority_tier), safe_num(n_candidates, 0)], na.rm = TRUE)
} else NA_real_

high_conf_candidates <- if (nrow(ranked_candidates) && "sensitivity_high_confidence_combined" %in% names(ranked_candidates)) {
  sum(safe_logical(ranked_candidates$sensitivity_high_confidence_combined), na.rm = TRUE)
} else NA_real_

cross_supported_families <- if (nrow(family_cross) && "has_direct_cross_genome_support" %in% names(family_cross)) {
  sum(safe_logical(family_cross$has_direct_cross_genome_support), na.rm = TRUE)
} else NA_real_

msa_pass_families <- if (nrow(msa_whole) && "msa_status" %in% names(msa_whole)) {
  sum(msa_whole$msa_status == "PASS", na.rm = TRUE)
} else NA_real_

workflow_numbers <- data.table(
  step = c("Intergenic opportunity space", "Primary recurrent repeats", "Predicted hairpin repeats", "Post-scan prioritized subset", "Cross-genome supported families", "MSA-reviewed families"),
  value = c(total_intergenic, primary_repeats, stringent_candidates, high_conf_candidates, cross_supported_families, msa_pass_families),
  label = c(
    ifelse(is.na(total_intergenic), "", format(total_intergenic, big.mark = ",")),
    ifelse(is.na(primary_repeats), "", format(primary_repeats, big.mark = ",")),
    ifelse(is.na(stringent_candidates), "", format(stringent_candidates, big.mark = ",")),
    ifelse(is.na(high_conf_candidates), "", format(high_conf_candidates, big.mark = ",")),
    ifelse(is.na(cross_supported_families), "", format(cross_supported_families, big.mark = ",")),
    ifelse(is.na(msa_pass_families), "", format(msa_pass_families, big.mark = ","))
  )
)
write_table(workflow_numbers, "workflow_numbers_used_in_figures.csv")

fig_manifest <- data.table()

###############################################################################
# 5. Figure 0: Repeat-first workflow step diagram
###############################################################################

make_workflow_figure <- function() {
  steps <- copy(workflow_numbers)
  steps[, idx := .I]
  steps[, x := idx]
  steps[, y := 1]
  steps[, xmin := x - 0.42]
  steps[, xmax := x + 0.42]
  steps[, ymin := 0.72]
  steps[, ymax := 1.28]
  steps[, fill_col := c(OKABE["sky"], OKABE["blue"], OKABE["green"], OKABE["orange"], OKABE["purple"], OKABE["vermillion"])]
  steps[, box_label := paste0(step, "\n", label)]
  
  arrows <- data.table(
    x = steps$x[-nrow(steps)] + 0.44,
    xend = steps$x[-1] - 0.44,
    y = 1,
    yend = 1
  )
  
  p <- ggplot() +
    geom_segment(data = arrows, aes(x = x, xend = xend, y = y, yend = yend),
                 arrow = arrow(length = unit(0.22, "inches"), type = "closed"),
                 linewidth = 1.1, color = OKABE["darkgrey"]) +
    geom_rect(data = steps, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = step),
              color = OKABE["black"], linewidth = 0.7, alpha = 0.95) +
    geom_text(data = steps, aes(x = x, y = y, label = box_label),
              color = "white", fontface = "bold", size = 4.1, lineheight = 0.92) +
    scale_fill_manual(values = setNames(steps$fill_col, steps$step)) +
    coord_cartesian(xlim = c(0.45, nrow(steps) + 0.55), ylim = c(0.45, 1.56), clip = "off") +
    labs(
      title = "Repeat-first workflow for candidate intergenic hairpin structures",
      subtitle = "Intergenic regions are not called repeats until self-BLAST shows recurrence; hairpin status is added after repeat discovery.",
      caption = "Note: this figure summarizes computational filtering and prioritization across the workflow."
    ) +
    theme_void(base_size = 16) +
    theme(
      legend.position = "none",
      plot.background = element_rect(fill = "white", color = NA),
      plot.title = element_text(face = "bold", size = 21, color = OKABE["black"], margin = margin(b = 8)),
      plot.subtitle = element_text(size = 14, color = OKABE["darkgrey"], margin = margin(b = 12)),
      plot.caption = element_text(size = 11, color = OKABE["darkgrey"], hjust = 0, margin = margin(t = 12))
    )
  p
}

fig_manifest <- rbind(fig_manifest, save_ppt_plot(make_workflow_figure(), "07b_redo_fig0_repeat_first_workflow", width = SLIDE_W, height = SLIDE_H))

###############################################################################
# 6. Figure 0B: stepwise interpretation structure
###############################################################################

guardrail_dt <- data.table(
  x = 1:5,
  y = 1,
  header = c("Where is it?", "Does it recur?", "Can it fold?", "Is it supported?", "Interpretation"),
  text = c(
    "Intergenic\nopportunity space",
    "Within-genome\nself-BLAST repeat",
    "Predicted\nstem-loop window",
    "Cross-genome\nBLAST + MSA QC",
    "Contextual\nhypothesis"
  ),
  potato = c("Not a repeat yet", "Primary repeat candidate", "Predicted structure", "Sequence support", "Contextual interpretation"),
  fill = c(OKABE["sky"], OKABE["blue"], OKABE["green"], OKABE["purple"], OKABE["orange"])
)

guard_arrows <- data.table(
  x = guardrail_dt$x[-nrow(guardrail_dt)] + 0.34,
  xend = guardrail_dt$x[-1] - 0.34,
  y = 1,
  yend = 1
)

p0b <- ggplot() +
  geom_segment(data = guard_arrows, aes(x = x, xend = xend, y = y, yend = yend),
               arrow = arrow(length = unit(0.18, "inches"), type = "closed"),
               linewidth = 1, color = OKABE["darkgrey"]) +
  geom_rect(data = guardrail_dt, aes(xmin = x - 0.34, xmax = x + 0.34, ymin = 0.7, ymax = 1.3, fill = header),
            color = OKABE["black"], linewidth = 0.65) +
  geom_text(data = guardrail_dt, aes(x = x, y = 1.13, label = header),
            color = "white", fontface = "bold", size = 3.9, lineheight = 0.9) +
  geom_text(data = guardrail_dt, aes(x = x, y = 0.94, label = text),
            color = "white", size = 3.6, lineheight = 0.9) +
  geom_text(data = guardrail_dt, aes(x = x, y = 0.55, label = potato),
            color = OKABE["darkgrey"], fontface = "italic", size = 3.5) +
  scale_fill_manual(values = setNames(guardrail_dt$fill, guardrail_dt$header)) +
  coord_cartesian(xlim = c(0.45, 5.55), ylim = c(0.35, 1.55), clip = "off") +
  labs(
    title = "Analysis workflow",
    subtitle = "From intergenic opportunity space to contextual interpretation.",
    caption = "Use this as the conceptual slide before the quantitative results."
  ) +
  theme_void(base_size = 16) +
  theme(
    legend.position = "none",
    plot.background = element_rect(fill = "white", color = NA),
    plot.title = element_text(face = "bold", size = 18, color = OKABE["black"], margin = margin(b = 8)),
    plot.subtitle = element_text(size = 12, color = OKABE["darkgrey"], margin = margin(b = 10)),
    plot.caption = element_text(size = 11, color = OKABE["darkgrey"], hjust = 0, margin = margin(t = 12))
  )
fig_manifest <- rbind(fig_manifest, save_ppt_plot(p0b, "07b_redo_fig0b_interpretation_steps", width = SLIDE_W, height = SLIDE_H))

###############################################################################
# 7. Figure 1: family cross-genome support
###############################################################################

if (nrow(family_cross) > 0) {
  fc <- copy(family_cross)
  for (cc in c("has_direct_cross_genome_support", "has_strong_cross_genome_support")) {
    if (cc %in% names(fc)) fc[, (cc) := safe_logical(get(cc))]
  }
  fc[, support_class := fifelse("has_strong_cross_genome_support" %in% names(fc) & has_strong_cross_genome_support,
                                "Strong cross-genome support",
                                fifelse("has_direct_cross_genome_support" %in% names(fc) & has_direct_cross_genome_support,
                                        "Direct cross-genome support", "No direct cross-genome support"))]
  class_sum <- fc[, .(n_families = .N), by = support_class]
  class_sum[, support_class := factor(support_class, levels = c("No direct cross-genome support", "Direct cross-genome support", "Strong cross-genome support"))]
  write_table(class_sum, "fig1_family_cross_genome_support.csv")
  
  p1 <- ggplot(class_sum, aes(x = support_class, y = n_families, fill = support_class)) +
    geom_col(width = 0.68, color = OKABE["black"], linewidth = 0.4) +
    geom_text(aes(label = n_families), vjust = -0.45, fontface = "bold", size = 6) +
    scale_fill_manual(values = SUPPORT_COLORS) +
    expand_limits(y = max(class_sum$n_families, na.rm = TRUE) * 1.18) +
    labs(
      title = "Most primary repeat families have cross-genome sequence support",
      subtitle = "Script 07 connects within-genome repeat families to direct cross-genome BLAST evidence.",
      x = NULL,
      y = "Primary repeat families",
      caption = "Note: cross-genome support here reflects sequence similarity across genomes."
    ) +
    ppt_theme() +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5), legend.position = "none")
  fig_manifest <- rbind(fig_manifest, save_ppt_plot(p1, "07b_redo_fig1_family_cross_genome_support"))
}

###############################################################################
# 8. Figure 2: candidate/family sensitivity after prioritization
###############################################################################

if (nrow(sens_candidate) > 0 && nrow(sens_family) > 0) {
  cs <- copy(sens_candidate)
  fs <- copy(sens_family)
  # Harmonize candidate columns
  ncol_c <- intersect(names(cs), c("n_candidates", "n_passing", "n"))[1]
  pcol_c <- intersect(names(cs), c("pct_candidates", "pct_passing", "pct"))[1]
  ncol_f <- intersect(names(fs), c("n_families", "n_passing", "n"))[1]
  pcol_f <- intersect(names(fs), c("pct_families", "pct_passing", "pct"))[1]
  idcol_c <- intersect(names(cs), c("sensitivity_id", "sensitivity_filter", "filter_id"))[1]
  idcol_f <- intersect(names(fs), c("sensitivity_id", "sensitivity_filter", "filter_id"))[1]
  if (!is.na(ncol_c) && !is.na(pcol_c) && !is.na(ncol_f) && !is.na(pcol_f) && !is.na(idcol_c) && !is.na(idcol_f)) {
    cs2 <- cs[, .(sensitivity_id = get(idcol_c), n = safe_num(get(ncol_c), 0), pct = safe_num(get(pcol_c), 0), unit = "Candidates")]
    fs2 <- fs[, .(sensitivity_id = get(idcol_f), n = safe_num(get(ncol_f), 0), pct = safe_num(get(pcol_f), 0), unit = "Families")]
    slong <- rbindlist(list(cs2, fs2), fill = TRUE)
    slong[, sensitivity_label := clean_label(sensitivity_id)]
    # Keep a meaningful order if S01/S02 etc are present.
    slong[, order_id := suppressWarnings(as.integer(gsub("[^0-9]", "", sensitivity_id)))]
    setorder(slong, order_id, sensitivity_id)
    slong[, sensitivity_label := factor(sensitivity_label, levels = unique(sensitivity_label))]
    write_table(slong, "fig2_post_scan_sensitivity_candidates_families.csv")
    
    p2 <- ggplot(slong, aes(x = sensitivity_label, y = pct, fill = unit)) +
      geom_col(position = position_dodge(width = 0.72), width = 0.66, color = OKABE["black"], linewidth = 0.25) +
      scale_y_continuous(labels = pct_label, limits = c(0, 1)) +
      scale_fill_manual(values = c("Candidates" = OKABE["green"], "Families" = OKABE["purple"])) +
      labs(
        title = "Sensitivity analysis narrows a broad hairpin-positive signal",
        subtitle = "The high permissive rate is expected; stricter filters define the cleaner candidate subset.",
        x = NULL,
        y = "Percent passing filter",
        fill = NULL,
        caption = "Note: sensitivity filters help define the cleaner computational candidate subset."
      ) +
      ppt_theme(base_size = 15) +
      theme(axis.text.x = element_text(angle = 32, hjust = 1))
    fig_manifest <- rbind(fig_manifest, save_ppt_plot(p2, "07b_redo_fig2_post_scan_sensitivity", width = SLIDE_W, height = SLIDE_H))
  }
}

###############################################################################
# 9. Figure 3: top family bubble plot
###############################################################################

family_source <- if (nrow(top_conserved_families) > 0) top_conserved_families else if (nrow(family_cross) > 0) family_cross else ranked_families

if (nrow(family_source) > 0) {
  fam <- copy(family_source)
  if (!"repeat_family_id" %in% names(fam) && "primary_repeat_family_id" %in% names(fam)) setnames(fam, "primary_repeat_family_id", "repeat_family_id")
  
  score_col <- intersect(names(fam), c("conservation_alignment_score", "family_priority_score", "best_candidate_priority_score"))[1]
  size_col <- intersect(names(fam), c("n_primary_repeat_candidates", "family_n_candidates", "n_candidates"))[1]
  cross_col <- intersect(names(fam), c("total_genomes_with_direct_support", "n_cross_genome_partner_genomes", "family_max_cross_genome_partner_genomes", "max_cross_genome_partner_genomes"))[1]
  tier_col <- intersect(names(fam), c("family_priority_tier", "top_candidate_tier", "conservation_support_class"))[1]
  rank_col <- intersect(names(fam), c("family_rank_for_alignment", "family_rank_overall", "rank"))[1]
  
  fam[, plot_score := if (!is.na(score_col)) safe_num(get(score_col), 0) else seq_len(.N)]
  fam[, plot_size := if (!is.na(size_col)) pmax(safe_num(get(size_col), 1), 1) else 1]
  fam[, plot_cross := if (!is.na(cross_col)) safe_num(get(cross_col), 0) else 0]
  fam[, plot_tier := if (!is.na(tier_col)) as.character(get(tier_col)) else "Candidate family"]
  fam[, plot_rank := if (!is.na(rank_col)) safe_num(get(rank_col), seq_len(.N)) else seq_len(.N)]
  setorder(fam, plot_rank, -plot_score)
  fam_top <- fam[1:min(TOP_N_FAMILIES, .N)]
  fam_top[, family_label := factor(repeat_family_id, levels = rev(repeat_family_id))]
  write_table(fam_top, "fig3_top_family_bubble_table.csv")
  
  p3 <- ggplot(fam_top, aes(x = plot_score, y = family_label, size = plot_size, fill = plot_cross)) +
    geom_point(shape = 21, color = OKABE["black"], alpha = 0.9, stroke = 0.45) +
    scale_size_continuous(range = c(3, 12), name = "Family size") +
    scale_fill_gradient(low = OKABE["sky"], high = OKABE["blue"], name = "Cross-genome\nsupport") +
    labs(
      title = "Top candidate families combine repeat support, hairpin strength, and conservation evidence",
      subtitle = "Bubble size marks family size; color marks direct cross-genome support where available.",
      x = "Candidate family score",
      y = NULL,
      caption = "Note: a higher rank indicates stronger computational support for follow-up review."
    ) +
    ppt_theme(base_size = 14) +
    theme(axis.text.x = element_text(angle = 0))
  fig_manifest <- rbind(fig_manifest, save_ppt_plot(p3, "07b_redo_fig3_top_family_bubble", width = SLIDE_W, height = SLIDE_H))
}

###############################################################################
# 10. Figure 4 and 5: MSA QC plots
###############################################################################

make_msa_qc_plot <- function(msa_dt, title, subtitle, filename_base, caption_extra = "") {
  if (nrow(msa_dt) == 0) return(data.table())
  dt <- copy(msa_dt)
  if (!"repeat_family_id" %in% names(dt) && "primary_repeat_family_id" %in% names(dt)) setnames(dt, "primary_repeat_family_id", "repeat_family_id")
  identity_col <- intersect(names(dt), c("mean_pairwise_identity", "median_pairwise_identity", "alignment_identity", "mean_identity"))[1]
  gap_col <- intersect(names(dt), c("gap_fraction", "mean_gap_fraction", "alignment_gap_fraction"))[1]
  nseq_col <- intersect(names(dt), c("n_sequences_input", "n_sequences", "n_input_sequences"))[1]
  genome_col <- intersect(names(dt), c("n_genomes_input", "n_genomes", "n_genomes_present"))[1]
  status_col <- intersect(names(dt), c("msa_status", "alignment_status"))[1]
  
  dt[, plot_identity := if (!is.na(identity_col)) safe_num(get(identity_col), NA_real_) else NA_real_]
  dt[, plot_gap := if (!is.na(gap_col)) safe_num(get(gap_col), NA_real_) else NA_real_]
  dt[, plot_nseq := if (!is.na(nseq_col)) pmax(safe_num(get(nseq_col), 1), 1) else 1]
  dt[, plot_ngenomes := if (!is.na(genome_col)) safe_num(get(genome_col), 1) else 1]
  dt[, plot_status := if (!is.na(status_col)) as.character(get(status_col)) else "not recorded"]
  dt <- dt[!is.na(plot_identity) & !is.na(plot_gap)]
  if (nrow(dt) == 0) return(data.table())
  write_table(dt, paste0(filename_base, "_table.csv"))
  
  p <- ggplot(dt, aes(x = plot_gap, y = plot_identity, size = plot_nseq, fill = plot_ngenomes)) +
    geom_point(shape = 21, color = OKABE["black"], alpha = 0.85, stroke = 0.45) +
    scale_fill_gradient(low = OKABE["yellow"], high = OKABE["blue"], name = "Genomes\nin input") +
    scale_size_continuous(range = c(3, 11), name = "Sequences") +
    scale_x_continuous(labels = pct_label) +
    scale_y_continuous(labels = pct_label, limits = c(0, 1)) +
    labs(
      title = title,
      subtitle = subtitle,
      x = "Alignment gap fraction",
      y = "Mean pairwise identity",
      caption = paste0("Note: MSA QC summarizes sequence consistency across selected alignments. ", caption_extra)
    ) +
    ppt_theme(base_size = 15) +
    theme(axis.text.x = element_text(angle = 0))
  save_ppt_plot(p, filename_base, width = SLIDE_W, height = SLIDE_H)
}

fig_manifest <- rbind(fig_manifest, make_msa_qc_plot(
  msa_whole,
  title = "Whole-repeat alignments support candidate sequence conservation",
  subtitle = "Selected repeat families passed MSA QC and can be used as alignment-backed examples.",
  filename_base = "07b_redo_fig4_whole_repeat_msa_qc"
), fill = TRUE)

fig_manifest <- rbind(fig_manifest, make_msa_qc_plot(
  msa_hairpin,
  title = "Hairpin-window alignments are useful QC, not cross-genome proof by themselves",
  subtitle = "Use this figure to inspect predicted hairpin windows after repeat-family prioritization.",
  filename_base = "07b_redo_fig5_hairpin_window_msa_qc",
  caption_extra = "If n_genomes_input = 1, interpret as within-family/window support rather than cross-genome hairpin conservation."
), fill = TRUE)

###############################################################################
# 11. Figure 6 omitted in this version
###############################################################################

# The top-family support heatmap from the prior version was omitted because
# it did not add enough beyond the bubble plot and MSA figures.

###############################################################################
# 12. Figure 7: whole-repeat vs hairpin-window identity comparison
###############################################################################

if (nrow(msa_whole) > 0 && nrow(msa_hairpin) > 0) {
  w <- copy(msa_whole)
  h <- copy(msa_hairpin)
  if (!"repeat_family_id" %in% names(w) && "primary_repeat_family_id" %in% names(w)) setnames(w, "primary_repeat_family_id", "repeat_family_id")
  if (!"repeat_family_id" %in% names(h) && "primary_repeat_family_id" %in% names(h)) setnames(h, "primary_repeat_family_id", "repeat_family_id")
  idw <- intersect(names(w), c("mean_pairwise_identity", "median_pairwise_identity", "alignment_identity", "mean_identity"))[1]
  idh <- intersect(names(h), c("mean_pairwise_identity", "median_pairwise_identity", "alignment_identity", "mean_identity"))[1]
  if (!is.na(idw) && !is.na(idh)) {
    cmp <- merge(
      w[, .(repeat_family_id, whole_repeat_identity = safe_num(get(idw), NA_real_))],
      h[, .(repeat_family_id, hairpin_window_identity = safe_num(get(idh), NA_real_))],
      by = "repeat_family_id", all = FALSE
    )
    cmp <- cmp[!is.na(whole_repeat_identity) & !is.na(hairpin_window_identity)]
    if (nrow(cmp) > 0) {
      write_table(cmp, "fig7_whole_vs_hairpin_identity.csv")
      p7 <- ggplot(cmp, aes(x = whole_repeat_identity, y = hairpin_window_identity)) +
        geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = OKABE["grey"], linewidth = 0.9) +
        geom_point(size = 4.2, shape = 21, fill = OKABE["green"], color = OKABE["black"], alpha = 0.85) +
        scale_x_continuous(labels = pct_label, limits = c(0, 1)) +
        scale_y_continuous(labels = pct_label, limits = c(0, 1)) +
        labs(
          title = "Whole-repeat vs hairpin-window identity",
          subtitle = "Mean MSA identity is compared at the full-repeat and local-window levels.",
          x = "Whole-repeat MSA identity",
          y = "Hairpin-window MSA identity",
          caption = "Note: similar sequence windows can help motivate structural hypotheses for follow-up analysis."
        ) +
        ppt_theme(base_size = 14) +
        theme(axis.text.x = element_text(angle = 0),
              plot.title = element_text(face = "bold", size = 18, color = OKABE["black"], margin = margin(b = 8)),
              plot.subtitle = element_text(size = 12, color = OKABE["darkgrey"], margin = margin(b = 10)))
      fig_manifest <- rbind(fig_manifest, save_ppt_plot(p7, "07b_redo_fig7_whole_vs_hairpin_identity", width = SLIDE_W, height = SLIDE_H))
    }
  }
}

###############################################################################
# 13. Figure 8: representative predicted hairpin / stem-loop structures
###############################################################################

select_hairpin_examples <- function() {
  hp <- if (nrow(hairpin_stringent) > 0) copy(hairpin_stringent) else copy(hairpin_permissive)
  if (nrow(hp) == 0) return(data.table())
  
  # Join candidate priority if available.
  if (nrow(ranked_candidates) > 0 && "best_hairpin_candidate_id" %in% names(ranked_candidates)) {
    join_cols <- c("repeat_candidate_id", "repeat_family_id", "genome_id", "candidate_priority_score", "candidate_priority_tier", "candidate_rank_overall", "candidate_rank_within_family")
    join_cols <- intersect(join_cols, names(ranked_candidates))
    rc <- unique(ranked_candidates[, ..join_cols])
    hp <- merge(hp, rc, by = intersect(c("repeat_candidate_id", "genome_id"), names(hp)), all.x = TRUE, suffixes = c("", "_ranked"))
    # Prefer ranked family ID if hairpin table has NA family ID.
    if ("repeat_family_id_ranked" %in% names(hp)) {
      hp[is.na(repeat_family_id) | repeat_family_id == "", repeat_family_id := repeat_family_id_ranked]
    }
  }
  
  # Ensure metrics exist.
  for (cc in c("hairpin_score", "stem_bp", "loop_bp", "mismatches", "arm_identity", "stem_gc_fraction")) {
    if (!cc %in% names(hp)) hp[, (cc) := NA_real_]
    hp[, (cc) := safe_num(get(cc), NA_real_)]
  }
  if (!"candidate_priority_score" %in% names(hp)) hp[, candidate_priority_score := safe_num(hairpin_score, 0)]
  if (!"candidate_priority_tier" %in% names(hp)) hp[, candidate_priority_tier := ifelse(stringent_hairpin %in% TRUE, "Stringent predicted hairpin", "Permissive predicted hairpin")]
  if (!"repeat_family_id" %in% names(hp)) hp[, repeat_family_id := NA_character_]
  
  # Pick diverse genomes/families where possible.
  setorder(hp, -candidate_priority_score, -hairpin_score, -stem_bp, mismatches)
  hp_unique <- hp[!duplicated(paste(genome_id, repeat_family_id))]
  if (nrow(hp_unique) < TOP_N_HAIRPINS) hp_unique <- hp[!duplicated(repeat_candidate_id)]
  hp_top <- hp_unique[1:min(TOP_N_HAIRPINS, .N)]
  hp_top[, panel_id := as.character(genome_id)]
  hp_top
}

hairpin_examples <- select_hairpin_examples()
write_table(hairpin_examples, "fig8_hairpin_examples_selected.csv")

make_hairpin_plot_data <- function(examples) {
  if (nrow(examples) == 0) return(list())
  pair_dt <- data.table()
  base_dt <- data.table()
  arc_dt <- data.table()
  label_dt <- data.table()
  backbone_dt <- data.table()
  
  for (i in seq_len(nrow(examples))) {
    row <- examples[i]
    sid <- as.character(row$panel_id)
    stem_full <- as.integer(row$stem_bp)
    loop_full <- as.integer(row$loop_bp)
    stem_show <- min(max(stem_full, 1L), 10L)
    left_seq <- toupper(as.character(row$left_arm_sequence))
    right_rc <- toupper(as.character(row$right_arm_reverse_complement))
    loop_seq <- toupper(as.character(row$loop_sequence))
    
    if (is.na(left_seq) || left_seq == "") left_seq <- paste(rep("N", stem_show), collapse = "")
    if (is.na(right_rc) || right_rc == "") right_rc <- paste(rep("N", stem_show), collapse = "")
    if (is.na(loop_seq) || loop_seq == "") loop_seq <- paste(rep("N", min(loop_full, 12)), collapse = "")
    
    left_chars <- strsplit(substr(left_seq, 1, stem_show), "")[[1]]
    right_chars <- strsplit(substr(right_rc, 1, stem_show), "")[[1]]
    if (length(left_chars) < stem_show) left_chars <- c(left_chars, rep("N", stem_show - length(left_chars)))
    if (length(right_chars) < stem_show) right_chars <- c(right_chars, rep("N", stem_show - length(right_chars)))
    yvals <- seq_len(stem_show)
    
    pair_dt <- rbind(pair_dt, data.table(
      panel_id = sid,
      x = 0.25,
      xend = 1.75,
      y = yvals,
      yend = yvals,
      pair_match = left_chars == right_chars
    ), fill = TRUE)
    
    base_dt <- rbind(base_dt, data.table(
      panel_id = sid,
      x = c(rep(0, stem_show), rep(2, stem_show)),
      y = c(yvals, yvals),
      base = c(left_chars, right_chars),
      side = rep(c("Left arm", "Right arm reverse-complement"), each = stem_show)
    ), fill = TRUE)
    
    # loop arc
    theta <- seq(pi, 0, length.out = max(30L, loop_full * 3L))
    arc_dt <- rbind(arc_dt, data.table(
      panel_id = sid,
      x = 1 + cos(theta),
      y = stem_show + 0.15 + sin(theta) * 1.15
    ), fill = TRUE)
    
    backbone_dt <- rbind(backbone_dt, data.table(
      panel_id = sid,
      x = c(0, 2), xend = c(0, 2), y = c(1, 1), yend = c(stem_show, stem_show)
    ), fill = TRUE)
    
    tier <- ifelse("candidate_priority_tier" %in% names(row), as.character(row$candidate_priority_tier), "candidate")
    label <- paste0(
      "stem ", stem_full, " bp | loop ", loop_full, " bp | mismatches ", row$mismatches,
      "\nidentity ", round(100 * safe_num(row$arm_identity, NA_real_), 1), "% | score ", round(safe_num(row$hairpin_score, NA_real_), 1),
      ""
    )
    label_dt <- rbind(label_dt, data.table(
      panel_id = sid,
      x = 1,
      y = -0.55,
      label = label,
      tier = tier,
      loop_label = ""
    ), fill = TRUE)
  }
  
  list(pair = pair_dt, base = base_dt, arc = arc_dt, label = label_dt, backbone = backbone_dt)
}

if (nrow(hairpin_examples) > 0) {
  hpdat <- make_hairpin_plot_data(hairpin_examples)
  if (nrow(hpdat$pair) > 0) {
    hpdat$pair[, pair_match_label := factor(ifelse(pair_match, "Matched pair", "Mismatch"),
                                            levels = c("Mismatch", "Matched pair"))]
  }
  if (nrow(hpdat$base) > 0) {
    hpdat$base[, side_label := factor(side, levels = c("Left arm", "Right arm reverse-complement"))]
  }
  p8 <- ggplot() +
    geom_segment(data = hpdat$pair, aes(x = x, xend = xend, y = y, yend = yend, color = pair_match_label),
                 linewidth = 0.8, alpha = 0.85) +
    geom_segment(data = hpdat$backbone, aes(x = x, xend = xend, y = y, yend = yend),
                 linewidth = 1.2, color = OKABE["black"], lineend = "round") +
    geom_path(data = hpdat$arc, aes(x = x, y = y), linewidth = 1.2, color = OKABE["black"], lineend = "round") +
    geom_point(data = hpdat$base, aes(x = x, y = y, fill = side_label), shape = 21, size = 5.5, color = OKABE["black"], stroke = 0.35) +
    geom_text(data = hpdat$base, aes(x = x, y = y, label = base), size = 3.2, fontface = "bold") +
    facet_wrap(~ panel_id, ncol = 2, scales = "fixed") +
    scale_color_manual(values = c("Mismatch" = OKABE["vermillion"], "Matched pair" = OKABE["blue"]),
                       name = "Paired bases", drop = FALSE) +
    scale_fill_manual(values = c("Left arm" = OKABE["sky"], "Right arm reverse-complement" = OKABE["yellow"]),
                      name = NULL, drop = FALSE) +
    coord_equal(xlim = c(-0.65, 2.65), ylim = c(0.2, 13.6), clip = "off") +
    labs(
      title = "Representative hairpin-loop schematics",
      subtitle = "Six selected candidate windows are shown as simplified stem-loop diagrams.",
      x = NULL,
      y = NULL,
      caption = "Selected examples summarize predicted stem-loop windows from the candidate set."
    ) +
    theme_void(base_size = 14) +
    theme(
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA),
      plot.title = element_text(face = "bold", size = 18, color = OKABE["black"], margin = margin(b = 8)),
      plot.subtitle = element_text(size = 12, color = OKABE["darkgrey"], margin = margin(b = 10)),
      plot.caption = element_text(size = 11, color = OKABE["darkgrey"], hjust = 0, margin = margin(t = 8)),
      strip.text = element_text(face = "bold", size = 9.2, lineheight = 0.95),
      legend.position = "bottom"
    )
  fig_manifest <- rbind(fig_manifest, save_ppt_plot(p8, "07b_redo_fig8_representative_hairpin_loop_structures", width = SLIDE_W, height = SLIDE_H * 1.28))
}

###############################################################################
# 14. Figure 9: one large PowerPoint-style hairpin explanatory schematic
###############################################################################

if (nrow(hairpin_examples) > 0) {
  one <- copy(hairpin_examples[1])
  one[, panel_id := paste0("Example: ", genome_id, " / ", repeat_family_id)]
  hp_one <- make_hairpin_plot_data(one)
  if (nrow(hp_one$pair) > 0) {
    hp_one$pair[, pair_match_label := factor(ifelse(pair_match, "Matched pair", "Mismatch"),
                                             levels = c("Mismatch", "Matched pair"))]
  }
  if (nrow(hp_one$base) > 0) {
    hp_one$base[, fill_col := ifelse(side == "Left arm", OKABE["sky"], OKABE["yellow"])]
  }
  
  # Side labels and step annotations
  ann <- data.table(
    x = c(-1.55, 3.55, 1, 1),
    y = c(8.5, 8.5, 18.1, -1.7),
    label = c(
      "left\nrepeat arm",
      "right arm\n(reverse-complement)",
      "predicted loop",
      "candidate hairpin window\ninside a recurrent intergenic repeat"
    ),
    color = c(OKABE["sky"], OKABE["yellow"], OKABE["green"], OKABE["darkgrey"])
  )
  
  p9 <- ggplot() +
    geom_segment(data = hp_one$pair, aes(x = x, xend = xend, y = y, yend = yend, color = pair_match_label),
                 linewidth = 1.2, alpha = 0.9) +
    geom_segment(data = hp_one$backbone, aes(x = x, xend = xend, y = y, yend = yend),
                 linewidth = 1.8, color = OKABE["black"], lineend = "round") +
    geom_path(data = hp_one$arc, aes(x = x, y = y), linewidth = 1.8, color = OKABE["black"], lineend = "round") +
    geom_point(data = hp_one$base, aes(x = x, y = y, fill = fill_col), shape = 21, size = 5.2, color = OKABE["black"], stroke = 0.45) +
    geom_text(data = hp_one$base, aes(x = x, y = y, label = base), size = 3.3, fontface = "bold") +
    geom_label(data = ann, aes(x = x, y = y, label = label, fill = color),
               color = "black", label.size = 0.25, size = 4.2, fontface = "bold", alpha = 0.95, lineheight = 0.9) +
    scale_color_manual(values = c("Mismatch" = OKABE["vermillion"], "Matched pair" = OKABE["blue"]),
                       name = "Base-pair match", drop = FALSE) +
    scale_fill_identity(guide = "none") +
    coord_equal(xlim = c(-2.2, 4.2), ylim = c(-2.25, 18.75), clip = "off") +
    labs(
      title = "Hairpin-repeat schematic",
      subtitle = "Paired repeat arms flank a predicted loop.",
      x = NULL,
      y = NULL,
      caption = "Note: this schematic illustrates how the candidate hairpin window is defined from the sequence."
    ) +
    theme_void(base_size = 16) +
    theme(
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA),
      plot.title = element_text(face = "bold", size = 18, color = OKABE["black"], margin = margin(b = 8)),
      plot.subtitle = element_text(size = 12, color = OKABE["darkgrey"], margin = margin(b = 10)),
      plot.caption = element_text(size = 11, color = OKABE["darkgrey"], hjust = 0, margin = margin(t = 8)),
      legend.position = "bottom"
    )
  fig_manifest <- rbind(fig_manifest, save_ppt_plot(p9, "07b_redo_fig9_explainer_hairpin_loop_schematic", width = SLIDE_W, height = SLIDE_H))
}

###############################################################################
# 15. Figure 10: MSA/conservation + hairpin candidate logic panel
###############################################################################

logic <- data.table(
  x = c(1, 2, 3, 4),
  y = 1,
  label = c(
    "Primary repeat\nfamily",
    "Cross-genome\nBLAST support",
    "Whole-repeat\nMSA QC",
    "Hairpin-window\nexample"
  ),
  sub = c(
    "within-genome recurrence",
    "sequence support",
    "alignment consistency",
    "predicted structure only"
  ),
  fill = c(OKABE["blue"], OKABE["sky"], OKABE["purple"], OKABE["green"])
)
logic_arrow <- data.table(x = c(1.28, 2.28, 3.28), xend = c(1.72, 2.72, 3.72), y = 1, yend = 1)

p10 <- ggplot() +
  geom_segment(data = logic_arrow, aes(x = x, xend = xend, y = y, yend = yend),
               arrow = arrow(length = unit(0.18, "inches"), type = "closed"),
               linewidth = 1.1, color = OKABE["darkgrey"]) +
  geom_rect(data = logic, aes(xmin = x - 0.28, xmax = x + 0.28, ymin = 0.72, ymax = 1.28, fill = label),
            color = OKABE["black"], linewidth = 0.6) +
  geom_text(data = logic, aes(x = x, y = 1.08, label = label),
            color = "white", fontface = "bold", size = 4.6, lineheight = 0.86) +
  geom_text(data = logic, aes(x = x, y = 0.85, label = sub),
            color = "white", size = 3.8, lineheight = 0.9) +
  annotate("text", x = 2.5, y = 0.47, label = "MSA supports sequence conservation and helps prioritize discussion-ready examples.",
           color = OKABE["darkgrey"], size = 4.2, fontface = "italic") +
  scale_fill_manual(values = setNames(logic$fill, logic$label)) +
  coord_cartesian(xlim = c(0.55, 4.45), ylim = c(0.25, 1.55), clip = "off") +
  labs(
    title = "Where MSA fits in the overall analysis workflow",
    subtitle = "MSA supports sequence conservation after repeat and hairpin prioritization; it does not replace experimental validation.",
    caption = "Use this as a slide bridge between conservation results and the representative hairpin schematics."
  ) +
  theme_void(base_size = 16) +
  theme(
    legend.position = "none",
    plot.background = element_rect(fill = "white", color = NA),
    plot.title = element_text(face = "bold", size = 23, color = OKABE["black"], margin = margin(b = 8)),
    plot.subtitle = element_text(size = 14, color = OKABE["darkgrey"], margin = margin(b = 10)),
    plot.caption = element_text(size = 11, color = OKABE["darkgrey"], hjust = 0, margin = margin(t = 8))
  )
fig_manifest <- rbind(fig_manifest, save_ppt_plot(p10, "07b_redo_fig10_where_msa_fits", width = SLIDE_W, height = SLIDE_H))


###############################################################################
# 16. Optional Figure 11: nested agglomerative clustering as secondary view
###############################################################################

if (RUN_CLUSTERING) {
  cluster_source <- if (nrow(top_conserved_families) > 0) top_conserved_families else if (nrow(family_cross) > 0) family_cross else ranked_families

  if (nrow(cluster_source) > 3) {
    cl <- copy(cluster_source)
    if (!"repeat_family_id" %in% names(cl) && "primary_repeat_family_id" %in% names(cl)) {
      setnames(cl, "primary_repeat_family_id", "repeat_family_id")
    }

    # Build a robust feature table from whatever columns are available.
    get_first_col <- function(dt, candidates) intersect(names(dt), candidates)[1]
    size_col <- get_first_col(cl, c("n_primary_repeat_candidates", "family_n_candidates", "n_candidates", "n_members"))
    score_col <- get_first_col(cl, c("conservation_alignment_score", "family_priority_score", "best_candidate_priority_score", "plot_score"))
    cross_col <- get_first_col(cl, c("total_genomes_with_direct_support", "n_cross_genome_partner_genomes", "family_max_cross_genome_partner_genomes", "max_cross_genome_partner_genomes"))
    tier_col <- get_first_col(cl, c("family_priority_tier", "top_candidate_tier", "conservation_support_class"))

    cl[, family_size := if (!is.na(size_col)) safe_num(get(size_col), 1) else 1]
    cl[, candidate_score := if (!is.na(score_col)) safe_num(get(score_col), 0) else 0]
    cl[, cross_genome_support := if (!is.na(cross_col)) safe_num(get(cross_col), 0) else 0]
    cl[, tier_numeric := if (!is.na(tier_col)) {
      tt <- normalize_family_tier(get(tier_col))
      fifelse(tt == "Family Tier 1", 4,
        fifelse(tt == "Family Tier 2", 3,
          fifelse(tt == "Family Tier 3", 2,
            fifelse(tt == "Family Tier 4", 1, 0))))
    } else 0]

    # Add MSA identity if available.
    if (nrow(msa_whole) > 0) {
      mw <- copy(msa_whole)
      if (!"repeat_family_id" %in% names(mw) && "primary_repeat_family_id" %in% names(mw)) {
        setnames(mw, "primary_repeat_family_id", "repeat_family_id")
      }
      id_col <- get_first_col(mw, c("mean_pairwise_identity", "median_pairwise_identity", "alignment_identity", "mean_identity"))
      if (!is.na(id_col)) {
        mw2 <- mw[, .(repeat_family_id, whole_repeat_msa_identity = safe_num(get(id_col), 0))]
        cl <- merge(cl, mw2, by = "repeat_family_id", all.x = TRUE)
      }
    }
    if (!"whole_repeat_msa_identity" %in% names(cl)) cl[, whole_repeat_msa_identity := 0]
    cl[, whole_repeat_msa_identity := safe_num(whole_repeat_msa_identity, 0)]

    # Choose the most informative subset for display.
    setorder(cl, -tier_numeric, -candidate_score, -family_size, -cross_genome_support)
    cl <- cl[seq_len(min(.N, TOP_N_HEATMAP))]

    feat <- cl[, .(
      repeat_family_id,
      `Family size` = family_size,
      `Candidate score` = candidate_score,
      `Cross-genome support` = cross_genome_support,
      `Priority tier` = tier_numeric,
      `Whole-repeat MSA identity` = whole_repeat_msa_identity
    )]

    mat <- as.matrix(feat[, -"repeat_family_id"])
    rownames(mat) <- feat$repeat_family_id
    mat_scaled <- scale(mat)
    mat_scaled[is.na(mat_scaled)] <- 0

    if (nrow(mat_scaled) > 3 && ncol(mat_scaled) > 1) {
      hc <- hclust(dist(mat_scaled), method = "ward.D2")
      ordered_families <- hc$labels[hc$order]
    } else {
      ordered_families <- feat$repeat_family_id
    }

    hm11 <- as.data.table(mat_scaled, keep.rownames = "repeat_family_id")
    hm11 <- melt(hm11, id.vars = "repeat_family_id", variable.name = "metric", value.name = "standardized_value")
    hm11[, repeat_family_id := factor(repeat_family_id, levels = rev(ordered_families))]
    hm11[, metric := factor(metric, levels = c("Family size", "Candidate score", "Cross-genome support", "Priority tier", "Whole-repeat MSA identity"))]
    write_table(hm11, "fig11_nested_agglomerative_clustering_secondary.csv")

    p11 <- ggplot(hm11, aes(x = metric, y = repeat_family_id, fill = standardized_value)) +
      geom_tile(color = "white", linewidth = 0.5) +
      scale_fill_gradient2(low = OKABE["sky"], mid = OKABE["white"], high = OKABE["vermillion"], midpoint = 0,
                           name = "Standardized\nfeature value") +
      labs(
        title = "Nested agglomerative clustering is a secondary organizing view",
        subtitle = "Families are clustered after repeat discovery, hairpin ranking, cross-genome support, and MSA QC—not used as the discovery engine.",
        x = NULL,
        y = NULL,
        caption = "Recommendation: include this as a discussion/supplemental figure if it clarifies family organization."
      ) +
      ppt_theme(base_size = 12) +
      theme(axis.text.x = element_text(angle = 28, hjust = 1))

    fig_manifest <- rbind(fig_manifest, save_ppt_plot(p11, "07b_redo_fig11_nested_agglomerative_clustering_secondary", width = SLIDE_W, height = SLIDE_H))
  }
}

###############################################################################
# 16. Final report and manifest
###############################################################################

fig_manifest <- unique(fig_manifest)
fwrite(fig_manifest, file.path(OUT_DIR, "07b_figure_manifest.csv"))

report_lines <- c(
  "# 07B PowerPoint-style conservation/alignment/hairpin figures",
  "",
  paste0("Generated: ", Sys.time()),
  paste0("Output folder: `", OUT_DIR, "`"),
  "",
  "## Figures generated",
  paste0("- ", basename(fig_manifest$figure)),
  "",
  "## Figure-generation notes",
  "- Repeat families are primary within-genome repeat candidates unless cross-genome support is explicitly shown.",
  "- Cross-genome support means sequence support, not validated conserved function.",
  "- Predicted hairpin diagrams are computational stem-loop candidates, not experimentally validated structures.",
  "- MSA QC supports alignment consistency, not causal mechanism.",
  "",
  "## Visual style",
  "- 16:9 slide-ready layouts.",
  "- White background.",
  "- Large narrative titles.",
  "- Okabe-Ito color-blind-safe palette.",
  "- PNG and PDF outputs.",
  "- Optional nested agglomerative clustering is a secondary organizing view, not the discovery engine."
)
writeLines(report_lines, con = file.path(REPORT_DIR, "07b_ppt_style_figure_report.md"))

message2("07B complete.")
message2("Figures written to: ", FIG_DIR)
message2("Manifest: ", file.path(OUT_DIR, "07b_figure_manifest.csv"))
