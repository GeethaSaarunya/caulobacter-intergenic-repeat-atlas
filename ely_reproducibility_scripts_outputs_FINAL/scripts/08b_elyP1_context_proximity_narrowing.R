#!/usr/bin/env Rscript

###############################################################################
# 08b_elyP1_context_proximity_narrowing.R
#
# Paper 1_thesis / Ely Caulobacter project
#
# Purpose:
#   Narrow Script 08 genomic-context results using biologically interpretable
#   proximity bands rather than treating a broad 5 kb neighborhood as the main
#   context result.
#
# What this script does:
#   1. Calculates where the best predicted hairpin window sits within each
#      BLAST-defined primary intergenic repeat candidate.
#   2. Classifies candidates by distance from the predicted hairpin window to
#      the nearest flanking gene boundary:
#        - 0–50 bp: terminator-compatible proximal window
#        - 51–100 bp: proximal flanking-gene window
#        - 101–250 bp: local intergenic neighborhood
#        - 251–500 bp: broader local neighborhood
#        - 501–1000 bp: sensitivity-only neighborhood
#        - >1000 bp: distal / not used for main context claims
#   3. Separately evaluates nearby annotated context features using the same
#      narrow windows (50, 100, 250, 500, 1000 bp).
#   4. Produces candidate-level, family-level, tier-level, and genome-level
#      summaries.
#
# Important wording:
#   Use "terminator-compatible" rather than "terminator" unless experimentally
#   validated. Use "proximal flanking-gene context" or "local intergenic
#   neighborhood" rather than function/mechanism claims.
#
# Inputs expected from Scripts 05–08:
#   - ranked_hairpin_repeat_candidates_all.csv
#   - best_hairpin_per_repeat_candidate.csv
#   - candidate_genomic_context_summary.csv
#   - family_genomic_context_summary.csv
#   - candidate_nearby_context_features_long.csv
#
# Outputs:
#   ~/Desktop/Ely/outputs_elyP1_paper1_thesis/08b_context_proximity_narrowing/
#
###############################################################################

rm(list = ls())

setwd("~/Desktop/Ely")

suppressPackageStartupMessages({
  library(data.table)
})

###############################################################################
# 0. Paths and configuration
###############################################################################

PROJECT_DIR <- getwd()
OUTPUT_ROOT <- file.path(PROJECT_DIR, "outputs_elyP1_paper1_thesis")
OUT_DIR     <- file.path(OUTPUT_ROOT, "08b_context_proximity_narrowing")
TABLE_DIR   <- file.path(OUT_DIR, "tables")
REPORT_DIR  <- file.path(OUT_DIR, "reports")

for (d in c(OUT_DIR, TABLE_DIR, REPORT_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# Narrow windows used for manuscript-facing context.
PROXIMAL_WINDOWS_BP <- c(50L, 100L, 250L, 500L, 1000L)

# Keep 5 kb only as historical Script 08 reference, not a main-result window.
BROAD_REFERENCE_WINDOW_BP <- 5000L

WRITE_DUCKDB <- tolower(Sys.getenv("ELYP1_08B_WRITE_DUCKDB", "true")) %in% c("true", "t", "1", "yes", "y")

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

pct <- function(n, d) {
  ifelse(is.na(d) | d == 0, NA_real_, as.numeric(n) / as.numeric(d))
}

first_existing_col <- function(dt, candidates) {
  out <- intersect(candidates, names(dt))
  if (length(out) == 0) return(NA_character_)
  out[1]
}

ensure_col <- function(dt, col, value = NA) {
  if (!col %in% names(dt)) dt[, (col) := value]
  invisible(dt)
}

find_file <- function(filename) {
  search_roots <- unique(c(
    file.path(OUTPUT_ROOT, "08_genomic_context"),
    file.path(OUTPUT_ROOT, "07_cross_genome_conservation_alignment"),
    file.path(OUTPUT_ROOT, "06_filter_rank_hairpin_repeat_candidates"),
    file.path(OUTPUT_ROOT, "05_hairpin_candidates"),
    OUTPUT_ROOT,
    PROJECT_DIR,
    "/mnt/data"
  ))

  direct <- c(
    file.path(PROJECT_DIR, filename),
    file.path(OUTPUT_ROOT, filename),
    file.path("/mnt/data", filename)
  )
  direct <- direct[file.exists(direct)]
  if (length(direct) > 0) {
    return(normalizePath(direct[1], winslash = "/", mustWork = TRUE))
  }

  for (root in search_roots) {
    if (!dir.exists(root)) next
    hits <- list.files(
      root,
      pattern = paste0("^", gsub("\\.", "\\\\.", filename), "$"),
      recursive = TRUE,
      full.names = TRUE
    )
    if (length(hits) > 0) {
      return(normalizePath(hits[1], winslash = "/", mustWork = TRUE))
    }
  }

  NA_character_
}

read_required <- function(filename) {
  path <- find_file(filename)
  if (is.na(path) || !file.exists(path)) {
    stop("Required input not found: ", filename)
  }
  message2("Reading: ", path)
  fread(path)
}

read_optional <- function(filename) {
  path <- find_file(filename)
  if (is.na(path) || !file.exists(path)) {
    message2("Optional input not found: ", filename)
    return(data.table())
  }
  message2("Reading: ", path)
  tryCatch(fread(path), error = function(e) {
    message2("Could not read ", filename, ": ", e$message)
    data.table()
  })
}

write_table <- function(dt, filename) {
  if (is.null(dt)) dt <- data.table()
  if (!is.data.table(dt)) dt <- as.data.table(dt)
  fwrite(dt, file.path(TABLE_DIR, filename))
}

proximity_band <- function(d) {
  d <- safe_num(d, NA_real_)
  fifelse(is.na(d), "unknown",
    fifelse(d <= 50, "A_terminator_compatible_0_50bp",
      fifelse(d <= 100, "B_proximal_flanking_gene_51_100bp",
        fifelse(d <= 250, "C_local_intergenic_neighborhood_101_250bp",
          fifelse(d <= 500, "D_broader_local_neighborhood_251_500bp",
            fifelse(d <= 1000, "E_sensitivity_only_501_1000bp",
              "F_distal_gt1000bp"
            )
          )
        )
      )
    )
  )
}

normalize_tier <- function(x) {
  y <- tolower(as.character(x))
  fifelse(grepl("tier[_ ]*1|high", y), "Tier 1",
    fifelse(grepl("tier[_ ]*2|stringent", y), "Tier 2",
      fifelse(grepl("tier[_ ]*3|permissive", y), "Tier 3",
        fifelse(grepl("tier[_ ]*4|low", y), "Tier 4", "Unassigned")
      )
    )
  )
}

make_context_label <- function(cat) {
  gsub("_", "/", gsub("^cat_", "", cat))
}

###############################################################################
# 2. Load inputs
###############################################################################

ranked_candidates <- read_required("ranked_hairpin_repeat_candidates_all.csv")
best_hairpin      <- read_required("best_hairpin_per_repeat_candidate.csv")
candidate_context <- read_required("candidate_genomic_context_summary.csv")
family_context    <- read_optional("family_genomic_context_summary.csv")
nearby_long       <- read_required("candidate_nearby_context_features_long.csv")

# Harmonize family ID names.
if (!"repeat_family_id" %in% names(ranked_candidates) && "primary_repeat_family_id" %in% names(ranked_candidates)) {
  setnames(ranked_candidates, "primary_repeat_family_id", "repeat_family_id")
}
if (!"repeat_family_id" %in% names(best_hairpin) && "primary_repeat_family_id" %in% names(best_hairpin)) {
  setnames(best_hairpin, "primary_repeat_family_id", "repeat_family_id")
}

# If best_hairpin has missing family IDs, borrow from ranked candidates.
if ("repeat_candidate_id" %in% names(best_hairpin) && "repeat_candidate_id" %in% names(ranked_candidates)) {
  rc_family <- unique(ranked_candidates[, .(repeat_candidate_id, ranked_repeat_family_id = repeat_family_id)])
  best_hairpin <- merge(best_hairpin, rc_family, by = "repeat_candidate_id", all.x = TRUE)
  if (!"repeat_family_id" %in% names(best_hairpin)) best_hairpin[, repeat_family_id := NA_character_]
  best_hairpin[is.na(repeat_family_id) | repeat_family_id == "", repeat_family_id := ranked_repeat_family_id]
  best_hairpin[, ranked_repeat_family_id := NULL]
}

###############################################################################
# 3. Candidate-level hairpin position within intergenic repeat
###############################################################################

# Keep one candidate row with flanking annotations and repeat metadata.
needed_candidate_cols <- intersect(names(ranked_candidates), c(
  "repeat_candidate_id", "repeat_family_id", "genome_id", "intergenic_id",
  "intergenic_start", "intergenic_end", "intergenic_length_bp", "locus_bp",
  "crosses_origin", "orientation_class",
  "upstream_feature_type", "upstream_locus_tag", "upstream_gene", "upstream_product",
  "upstream_strand", "upstream_end",
  "downstream_feature_type", "downstream_locus_tag", "downstream_gene", "downstream_product",
  "downstream_strand", "downstream_start",
  "candidate_priority_tier", "candidate_priority_score",
  "any_stringent_hairpin", "any_permissive_hairpin",
  "best_stem_bp", "best_loop_bp", "best_arm_identity", "best_mismatches",
  "scan_truncated", "n_cross_genome_partner_genomes", "best_bitscore", "best_pident"
))

cand_base <- unique(ranked_candidates[, ..needed_candidate_cols])

# Bring in best hairpin coordinates.
needed_hp_cols <- intersect(names(best_hairpin), c(
  "repeat_candidate_id", "hairpin_candidate_id", "hairpin_start_in_repeat",
  "hairpin_end_in_repeat", "hairpin_total_bp", "stem_bp", "loop_bp",
  "mismatches", "arm_identity", "stem_gc_fraction", "hairpin_score",
  "low_complexity_flag", "permissive_hairpin", "stringent_hairpin",
  "scan_truncated", "repeat_sequence_bp", "scan_sequence_bp"
))
hp_base <- unique(best_hairpin[, ..needed_hp_cols])

candidate_prox <- merge(cand_base, hp_base, by = "repeat_candidate_id", all.x = TRUE, suffixes = c("", "_hairpin"))

# Fill key columns if absent.
for (cc in c("repeat_family_id", "genome_id", "intergenic_id", "candidate_priority_tier")) ensure_col(candidate_prox, cc, NA_character_)
for (cc in c("intergenic_start", "intergenic_end", "intergenic_length_bp",
             "upstream_end", "downstream_start", "locus_bp",
             "hairpin_start_in_repeat", "hairpin_end_in_repeat",
             "hairpin_total_bp", "stem_bp", "loop_bp", "mismatches",
             "arm_identity", "stem_gc_fraction", "hairpin_score",
             "candidate_priority_score", "n_cross_genome_partner_genomes")) {
  ensure_col(candidate_prox, cc, NA_real_)
}

candidate_prox[, candidate_tier_clean := normalize_tier(candidate_priority_tier)]
candidate_prox[, intergenic_length_bp := safe_num(intergenic_length_bp, NA_real_)]
candidate_prox[, hairpin_start_in_repeat := safe_num(hairpin_start_in_repeat, NA_real_)]
candidate_prox[, hairpin_end_in_repeat := safe_num(hairpin_end_in_repeat, NA_real_)]

# Hairpin-to-flanking-boundary distances.
# This uses the repeat/intergenic sequence coordinate system. It is intentionally
# a position-compatible proxy, not experimental terminator assignment.
candidate_prox[, distance_hairpin_to_upstream_boundary_bp :=
                 fifelse(!is.na(hairpin_start_in_repeat), pmax(hairpin_start_in_repeat - 1, 0), NA_real_)]
candidate_prox[, distance_hairpin_to_downstream_boundary_bp :=
                 fifelse(!is.na(intergenic_length_bp) & !is.na(hairpin_end_in_repeat),
                         pmax(intergenic_length_bp - hairpin_end_in_repeat, 0), NA_real_)]
candidate_prox[, nearest_flanking_boundary_bp :=
                 pmin(distance_hairpin_to_upstream_boundary_bp,
                      distance_hairpin_to_downstream_boundary_bp,
                      na.rm = TRUE)]
candidate_prox[is.infinite(nearest_flanking_boundary_bp), nearest_flanking_boundary_bp := NA_real_]

candidate_prox[, hairpin_proximity_band := proximity_band(nearest_flanking_boundary_bp)]

# Direction-aware compatibility categories.
# Terminator-compatible: hairpin is close to the downstream side of a CDS/gene
# in the direction of transcription. This is a computational positioning flag.
candidate_prox[, upstream_strand := as.character(upstream_strand)]
candidate_prox[, downstream_strand := as.character(downstream_strand)]
candidate_prox[, terminator_compatible_50bp :=
                 (upstream_strand == "+" & distance_hairpin_to_upstream_boundary_bp <= 50) |
                 (downstream_strand == "-" & distance_hairpin_to_downstream_boundary_bp <= 50)]
candidate_prox[is.na(terminator_compatible_50bp), terminator_compatible_50bp := FALSE]

# Promoter-proximal compatible: hairpin is close to the upstream side of a gene.
candidate_prox[, promoter_proximal_compatible_100bp :=
                 (downstream_strand == "+" & distance_hairpin_to_downstream_boundary_bp <= 100) |
                 (upstream_strand == "-" & distance_hairpin_to_upstream_boundary_bp <= 100)]
candidate_prox[is.na(promoter_proximal_compatible_100bp), promoter_proximal_compatible_100bp := FALSE]

candidate_prox[, proximal_flanking_gene_100bp := nearest_flanking_boundary_bp <= 100]
candidate_prox[, local_intergenic_neighborhood_250bp := nearest_flanking_boundary_bp <= 250]
candidate_prox[, broader_local_neighborhood_500bp := nearest_flanking_boundary_bp <= 500]
candidate_prox[, sensitivity_neighborhood_1000bp := nearest_flanking_boundary_bp <= 1000]

for (cc in c("proximal_flanking_gene_100bp", "local_intergenic_neighborhood_250bp",
             "broader_local_neighborhood_500bp", "sensitivity_neighborhood_1000bp")) {
  candidate_prox[is.na(get(cc)), (cc) := FALSE]
}

# Genomic-coordinate approximation for non-origin-crossing candidates.
candidate_prox[, hairpin_genomic_start_approx :=
                 fifelse(!is.na(intergenic_start) & !is.na(hairpin_start_in_repeat),
                         safe_num(intergenic_start) + hairpin_start_in_repeat - 1, NA_real_)]
candidate_prox[, hairpin_genomic_end_approx :=
                 fifelse(!is.na(intergenic_start) & !is.na(hairpin_end_in_repeat),
                         safe_num(intergenic_start) + hairpin_end_in_repeat - 1, NA_real_)]

# Main interpretation category.
candidate_prox[, positioning_interpretation := fifelse(
  terminator_compatible_50bp,
  "terminator-compatible proximal hairpin-repeat candidate",
  fifelse(
    promoter_proximal_compatible_100bp,
    "promoter-proximal compatible hairpin-repeat candidate",
    fifelse(
      local_intergenic_neighborhood_250bp,
      "local intergenic neighborhood candidate",
      fifelse(
        broader_local_neighborhood_500bp,
        "broader local neighborhood candidate",
        fifelse(
          sensitivity_neighborhood_1000bp,
          "sensitivity-only proximal neighborhood candidate",
          "distal candidate for context interpretation"
        )
      )
    )
  )
)]

write_table(candidate_prox, "candidate_hairpin_position_proximity_bands.csv")

###############################################################################
# 4. Narrowed context-feature windows from Script 08 nearby features
###############################################################################

# Categories to evaluate in narrower windows.
context_flag_cols <- intersect(names(nearby_long), c(
  "cat_regulatory_or_transcription",
  "cat_recombination_or_integrase",
  "cat_mobile_element",
  "cat_phage_or_prophage",
  "cat_defense_or_stress",
  "cat_transport_or_membrane",
  "cat_signaling_or_motility",
  "cat_hypothetical",
  "cat_rna_feature",
  "cat_repeat_region_annotation"
))

nearby <- copy(nearby_long)
nearby[, distance_to_candidate_bp := safe_num(distance_to_candidate_bp, NA_real_)]
nearby[, any_context_category := safe_logical(any_context_category)]
for (cc in context_flag_cols) nearby[, (cc) := safe_logical(get(cc))]

# Long table: candidate x feature x context category x window.
window_tables <- vector("list", length(PROXIMAL_WINDOWS_BP))
names(window_tables) <- paste0(PROXIMAL_WINDOWS_BP, "bp")

for (w in PROXIMAL_WINDOWS_BP) {
  tmp <- nearby[!is.na(distance_to_candidate_bp) & distance_to_candidate_bp <= w]
  if (nrow(tmp) == 0) {
    window_tables[[paste0(w, "bp")]] <- data.table()
    next
  }

  long <- melt(
    tmp,
    id.vars = intersect(names(tmp), c(
      "candidate_context_id", "repeat_candidate_id", "repeat_family_id", "genome_id",
      "intergenic_id", "feature_id", "feature_type", "locus_tag", "gene", "product",
      "context_class", "distance_to_candidate_bp", "relative_position",
      "candidate_priority_tier", "candidate_priority_score"
    )),
    measure.vars = context_flag_cols,
    variable.name = "context_category",
    value.name = "category_present"
  )
  long <- long[category_present %in% TRUE]
  long[, window_bp := w]
  long[, context_category_label := make_context_label(context_category)]

  window_tables[[paste0(w, "bp")]] <- long
}

context_prox_long <- rbindlist(window_tables, fill = TRUE)
write_table(context_prox_long, "candidate_context_features_narrow_windows_long.csv")

# Candidate-level summary by window.
candidate_context_window_summary <- rbindlist(lapply(PROXIMAL_WINDOWS_BP, function(w) {
  in_w <- nearby[!is.na(distance_to_candidate_bp) & distance_to_candidate_bp <= w]

  base_ids <- unique(candidate_prox[, .(
    repeat_candidate_id, repeat_family_id, genome_id,
    candidate_priority_tier, candidate_tier_clean,
    hairpin_proximity_band, nearest_flanking_boundary_bp,
    terminator_compatible_50bp,
    promoter_proximal_compatible_100bp,
    local_intergenic_neighborhood_250bp,
    positioning_interpretation
  )])

  if (nrow(in_w) == 0) {
    out <- copy(base_ids)
    out[, window_bp := w]
    out[, n_context_features_in_window := 0L]
    out[, n_flagged_context_features_in_window := 0L]
    for (cc in context_flag_cols) out[, (sub("^cat_", "any_", cc)) := FALSE]
    return(out)
  }

  for (cc in context_flag_cols) in_w[, (cc) := safe_logical(get(cc))]

  summed <- in_w[, c(
    .(
      n_context_features_in_window = .N,
      n_flagged_context_features_in_window = sum(any_context_category %in% TRUE, na.rm = TRUE),
      nearest_feature_in_window_bp = min(distance_to_candidate_bp, na.rm = TRUE)
    ),
    lapply(.SD, function(z) any(z %in% TRUE, na.rm = TRUE))
  ),
  by = .(repeat_candidate_id),
  .SDcols = context_flag_cols]

  setnames(summed, context_flag_cols, sub("^cat_", "any_", context_flag_cols))

  out <- merge(base_ids, summed, by = "repeat_candidate_id", all.x = TRUE)
  out[, window_bp := w]
  out[is.na(n_context_features_in_window), n_context_features_in_window := 0L]
  out[is.na(n_flagged_context_features_in_window), n_flagged_context_features_in_window := 0L]
  out[is.na(nearest_feature_in_window_bp), nearest_feature_in_window_bp := NA_real_]
  bool_cols <- grep("^any_", names(out), value = TRUE)
  for (bc in bool_cols) out[is.na(get(bc)), (bc) := FALSE]
  out
}), fill = TRUE)

write_table(candidate_context_window_summary, "candidate_context_proximity_window_summary.csv")

###############################################################################
# 5. Manuscript-facing narrowed subsets
###############################################################################

# Candidate classes useful for tables and review.
terminator_50 <- candidate_context_window_summary[
  window_bp == 50 &
    terminator_compatible_50bp %in% TRUE
]
promoter_100 <- candidate_context_window_summary[
  window_bp == 100 &
    promoter_proximal_compatible_100bp %in% TRUE
]
local_250 <- candidate_context_window_summary[
  window_bp == 250 &
    local_intergenic_neighborhood_250bp %in% TRUE
]

# Strong local context subset:
# Tier 1/2 + stringent hairpin if available + local <=250 bp + at least one
# regulatory/recombination/mobile/defense/RNA category within 250 bp.
strong_context_cols <- intersect(names(candidate_context_window_summary), c(
  "any_regulatory_or_transcription",
  "any_recombination_or_integrase",
  "any_mobile_element",
  "any_defense_or_stress",
  "any_rna_feature",
  "any_phage_or_prophage"
))

candidate_context_window_summary[, any_selected_local_context :=
                                   Reduce(`|`, lapply(.SD, function(z) z %in% TRUE)),
                                 .SDcols = strong_context_cols]

main_local_subset <- candidate_context_window_summary[
  window_bp == 250 &
    candidate_tier_clean %in% c("Tier 1", "Tier 2") &
    local_intergenic_neighborhood_250bp %in% TRUE &
    any_selected_local_context %in% TRUE
]

write_table(terminator_50, "terminator_compatible_candidates_50bp.csv")
write_table(promoter_100, "promoter_proximal_candidates_100bp.csv")
write_table(local_250, "local_intergenic_neighborhood_candidates_250bp.csv")
write_table(main_local_subset, "main_local_context_candidate_subset_250bp.csv")

###############################################################################
# 6. Summaries: candidate, family, tier, genome
###############################################################################

# Overall by window.
context_window_narrowing_summary <- candidate_context_window_summary[, .(
  n_candidates = uniqueN(repeat_candidate_id),
  n_with_any_flagged_context = sum(n_flagged_context_features_in_window > 0, na.rm = TRUE),
  pct_with_any_flagged_context = pct(sum(n_flagged_context_features_in_window > 0, na.rm = TRUE), uniqueN(repeat_candidate_id)),
  n_regulatory_or_transcription = sum(any_regulatory_or_transcription %in% TRUE, na.rm = TRUE),
  pct_regulatory_or_transcription = pct(sum(any_regulatory_or_transcription %in% TRUE, na.rm = TRUE), uniqueN(repeat_candidate_id)),
  n_recombination_or_integrase = sum(any_recombination_or_integrase %in% TRUE, na.rm = TRUE),
  pct_recombination_or_integrase = pct(sum(any_recombination_or_integrase %in% TRUE, na.rm = TRUE), uniqueN(repeat_candidate_id)),
  n_mobile_element = sum(any_mobile_element %in% TRUE, na.rm = TRUE),
  pct_mobile_element = pct(sum(any_mobile_element %in% TRUE, na.rm = TRUE), uniqueN(repeat_candidate_id)),
  n_phage_or_prophage = sum(any_phage_or_prophage %in% TRUE, na.rm = TRUE),
  pct_phage_or_prophage = pct(sum(any_phage_or_prophage %in% TRUE, na.rm = TRUE), uniqueN(repeat_candidate_id)),
  n_defense_or_stress = if ("any_defense_or_stress" %in% names(.SD)) sum(any_defense_or_stress %in% TRUE, na.rm = TRUE) else NA_integer_
), by = window_bp]

setorder(context_window_narrowing_summary, window_bp)
write_table(context_window_narrowing_summary, "context_window_narrowing_summary.csv")

# Hairpin position bands independent of nearby feature annotation.
hairpin_position_band_summary <- candidate_prox[, .(
  n_candidates = .N,
  n_tier1 = sum(candidate_tier_clean == "Tier 1", na.rm = TRUE),
  n_tier2 = sum(candidate_tier_clean == "Tier 2", na.rm = TRUE),
  n_stringent = sum(safe_logical(stringent_hairpin) | safe_logical(any_stringent_hairpin), na.rm = TRUE),
  median_candidate_priority_score = median(safe_num(candidate_priority_score), na.rm = TRUE),
  median_hairpin_score = median(safe_num(hairpin_score), na.rm = TRUE)
), by = hairpin_proximity_band]

hairpin_position_band_summary[, pct_candidates := n_candidates / sum(n_candidates)]
setorder(hairpin_position_band_summary, hairpin_proximity_band)
write_table(hairpin_position_band_summary, "hairpin_position_band_summary.csv")

# Direction-aware categories.
directional_position_summary <- candidate_prox[, .(
  n_candidates = .N,
  n_terminator_compatible_50bp = sum(terminator_compatible_50bp, na.rm = TRUE),
  pct_terminator_compatible_50bp = pct(sum(terminator_compatible_50bp, na.rm = TRUE), .N),
  n_promoter_proximal_compatible_100bp = sum(promoter_proximal_compatible_100bp, na.rm = TRUE),
  pct_promoter_proximal_compatible_100bp = pct(sum(promoter_proximal_compatible_100bp, na.rm = TRUE), .N),
  n_local_intergenic_neighborhood_250bp = sum(local_intergenic_neighborhood_250bp, na.rm = TRUE),
  pct_local_intergenic_neighborhood_250bp = pct(sum(local_intergenic_neighborhood_250bp, na.rm = TRUE), .N)
)]

write_table(directional_position_summary, "directional_position_summary.csv")

# By tier.
context_by_tier_narrowed <- candidate_context_window_summary[, .(
  n_candidates = uniqueN(repeat_candidate_id),
  n_with_any_flagged_context = sum(n_flagged_context_features_in_window > 0, na.rm = TRUE),
  pct_with_any_flagged_context = pct(sum(n_flagged_context_features_in_window > 0, na.rm = TRUE), uniqueN(repeat_candidate_id)),
  n_regulatory_or_transcription = sum(any_regulatory_or_transcription %in% TRUE, na.rm = TRUE),
  n_recombination_or_integrase = sum(any_recombination_or_integrase %in% TRUE, na.rm = TRUE),
  n_mobile_element = sum(any_mobile_element %in% TRUE, na.rm = TRUE),
  n_phage_or_prophage = sum(any_phage_or_prophage %in% TRUE, na.rm = TRUE)
), by = .(window_bp, candidate_tier_clean)]

setorder(context_by_tier_narrowed, window_bp, candidate_tier_clean)
write_table(context_by_tier_narrowed, "context_by_tier_narrowed.csv")

# By genome.
context_by_genome_narrowed <- candidate_context_window_summary[, .(
  n_candidates = uniqueN(repeat_candidate_id),
  n_with_any_flagged_context = sum(n_flagged_context_features_in_window > 0, na.rm = TRUE),
  pct_with_any_flagged_context = pct(sum(n_flagged_context_features_in_window > 0, na.rm = TRUE), uniqueN(repeat_candidate_id)),
  n_regulatory_or_transcription = sum(any_regulatory_or_transcription %in% TRUE, na.rm = TRUE),
  n_recombination_or_integrase = sum(any_recombination_or_integrase %in% TRUE, na.rm = TRUE),
  n_mobile_element = sum(any_mobile_element %in% TRUE, na.rm = TRUE),
  n_phage_or_prophage = sum(any_phage_or_prophage %in% TRUE, na.rm = TRUE)
), by = .(window_bp, genome_id)]

setorder(context_by_genome_narrowed, window_bp, genome_id)
write_table(context_by_genome_narrowed, "context_by_genome_narrowed.csv")

# Family-level summary by window.
family_context_narrowed <- candidate_context_window_summary[, .(
  n_candidates = uniqueN(repeat_candidate_id),
  n_candidates_with_any_flagged_context = sum(n_flagged_context_features_in_window > 0, na.rm = TRUE),
  pct_candidates_with_any_flagged_context = pct(sum(n_flagged_context_features_in_window > 0, na.rm = TRUE), uniqueN(repeat_candidate_id)),
  any_flagged_context = any(n_flagged_context_features_in_window > 0, na.rm = TRUE),
  any_regulatory_or_transcription = any(any_regulatory_or_transcription %in% TRUE, na.rm = TRUE),
  any_recombination_or_integrase = any(any_recombination_or_integrase %in% TRUE, na.rm = TRUE),
  any_mobile_element = any(any_mobile_element %in% TRUE, na.rm = TRUE),
  any_phage_or_prophage = any(any_phage_or_prophage %in% TRUE, na.rm = TRUE),
  n_terminator_compatible_50bp = sum(terminator_compatible_50bp, na.rm = TRUE),
  n_promoter_proximal_compatible_100bp = sum(promoter_proximal_compatible_100bp, na.rm = TRUE),
  n_local_intergenic_neighborhood_250bp = sum(local_intergenic_neighborhood_250bp, na.rm = TRUE)
), by = .(window_bp, repeat_family_id)]

write_table(family_context_narrowed, "family_context_proximity_window_summary.csv")

family_window_summary <- family_context_narrowed[, .(
  n_families = uniqueN(repeat_family_id),
  n_families_with_any_flagged_context = sum(any_flagged_context, na.rm = TRUE),
  pct_families_with_any_flagged_context = pct(sum(any_flagged_context, na.rm = TRUE), uniqueN(repeat_family_id)),
  n_families_regulatory_or_transcription = sum(any_regulatory_or_transcription, na.rm = TRUE),
  n_families_recombination_or_integrase = sum(any_recombination_or_integrase, na.rm = TRUE),
  n_families_mobile_element = sum(any_mobile_element, na.rm = TRUE),
  n_families_phage_or_prophage = sum(any_phage_or_prophage, na.rm = TRUE)
), by = window_bp]

setorder(family_window_summary, window_bp)
write_table(family_window_summary, "family_window_narrowing_summary.csv")

###############################################################################
# 7. Context category x window table
###############################################################################

if (nrow(context_prox_long) > 0) {
  context_category_by_window <- context_prox_long[, .(
    n_feature_rows = .N,
    n_candidates = uniqueN(repeat_candidate_id),
    n_families = uniqueN(repeat_family_id),
    nearest_feature_bp = min(distance_to_candidate_bp, na.rm = TRUE),
    median_feature_distance_bp = median(distance_to_candidate_bp, na.rm = TRUE)
  ), by = .(window_bp, context_category, context_category_label)]

  setorder(context_category_by_window, window_bp, context_category_label)
} else {
  context_category_by_window <- data.table(
    window_bp = integer(),
    context_category = character(),
    context_category_label = character(),
    n_feature_rows = integer(),
    n_candidates = integer(),
    n_families = integer(),
    nearest_feature_bp = numeric(),
    median_feature_distance_bp = numeric()
  )
}

write_table(context_category_by_window, "context_category_by_narrow_window.csv")

###############################################################################
# 8. Top narrowed candidates/families for manual review
###############################################################################

candidate_review <- merge(
  candidate_prox,
  candidate_context_window_summary[window_bp == 250],
  by = c("repeat_candidate_id", "repeat_family_id", "genome_id",
         "candidate_priority_tier", "candidate_tier_clean",
         "hairpin_proximity_band", "nearest_flanking_boundary_bp",
         "terminator_compatible_50bp", "promoter_proximal_compatible_100bp",
         "local_intergenic_neighborhood_250bp", "positioning_interpretation"),
  all.x = TRUE
)

candidate_review[, review_priority_score :=
                   safe_num(candidate_priority_score, 0) +
                   fifelse(terminator_compatible_50bp, 10, 0) +
                   fifelse(promoter_proximal_compatible_100bp, 6, 0) +
                   fifelse(local_intergenic_neighborhood_250bp, 4, 0) +
                   fifelse(any_regulatory_or_transcription %in% TRUE, 3, 0) +
                   fifelse(any_recombination_or_integrase %in% TRUE, 3, 0) +
                   fifelse(any_mobile_element %in% TRUE, 2, 0) +
                   fifelse(any_phage_or_prophage %in% TRUE, 1, 0)]

setorder(candidate_review, -review_priority_score, nearest_flanking_boundary_bp)

top_narrowed_candidates_for_review <- candidate_review[seq_len(min(.N, 100))]
write_table(top_narrowed_candidates_for_review, "top_narrowed_context_candidates_for_manual_review.csv")

family_review <- family_context_narrowed[window_bp == 250]
if (nrow(family_context) > 0 && "repeat_family_id" %in% names(family_context)) {
  extra_cols <- intersect(names(family_context), c(
    "repeat_family_id", "family_priority_tier", "family_priority_score",
    "best_candidate_priority_score", "conservation_alignment_score",
    "has_direct_cross_genome_support", "has_strong_cross_genome_support",
    "total_genomes_with_direct_support", "top_flanking_contexts"
  ))
  family_review <- merge(family_review, unique(family_context[, ..extra_cols]), by = "repeat_family_id", all.x = TRUE)
}

family_review[, family_review_priority_score :=
                safe_num(family_priority_score, 0) +
                safe_num(conservation_alignment_score, 0) +
                fifelse(any_regulatory_or_transcription, 5, 0) +
                fifelse(any_recombination_or_integrase, 4, 0) +
                fifelse(any_mobile_element, 3, 0) +
                fifelse(any_phage_or_prophage, 1, 0) +
                pmin(n_local_intergenic_neighborhood_250bp, 10)]

setorder(family_review, -family_review_priority_score, -n_candidates)

top_narrowed_families_for_review <- family_review[seq_len(min(.N, 50))]
write_table(top_narrowed_families_for_review, "top_narrowed_context_families_for_manual_review.csv")

###############################################################################
# 9. Optional DuckDB output
###############################################################################

duckdb_written <- FALSE
if (WRITE_DUCKDB && requireNamespace("DBI", quietly = TRUE) && requireNamespace("duckdb", quietly = TRUE)) {
  db_path <- file.path(OUT_DIR, "08b_context_proximity_narrowing.duckdb")
  if (file.exists(db_path)) file.remove(db_path)
  con <- DBI::dbConnect(duckdb::duckdb(), dbdir = db_path, read_only = FALSE)
  on.exit(try(DBI::dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)

  safe_db_write <- function(name, value) {
    if (is.null(value)) value <- data.table()
    if (!is.data.table(value)) value <- as.data.table(value)
    if (ncol(value) == 0) value <- data.table(empty_table_placeholder = character())
    DBI::dbWriteTable(con, name, as.data.frame(value), overwrite = TRUE)
  }

  safe_db_write("candidate_hairpin_position_proximity_bands", candidate_prox)
  safe_db_write("candidate_context_features_narrow_windows_long", context_prox_long)
  safe_db_write("candidate_context_proximity_window_summary", candidate_context_window_summary)
  safe_db_write("family_context_proximity_window_summary", family_context_narrowed)
  safe_db_write("context_window_narrowing_summary", context_window_narrowing_summary)
  safe_db_write("family_window_narrowing_summary", family_window_summary)
  safe_db_write("context_category_by_narrow_window", context_category_by_window)
  safe_db_write("top_narrowed_context_candidates_for_manual_review", top_narrowed_candidates_for_review)
  safe_db_write("top_narrowed_context_families_for_manual_review", top_narrowed_families_for_review)

  duckdb_written <- TRUE
}

###############################################################################
# 10. Report
###############################################################################

n_total <- nrow(candidate_prox)
n_terminator <- sum(candidate_prox$terminator_compatible_50bp, na.rm = TRUE)
n_promoter <- sum(candidate_prox$promoter_proximal_compatible_100bp, na.rm = TRUE)
n_local250 <- sum(candidate_prox$local_intergenic_neighborhood_250bp, na.rm = TRUE)
n_main_local <- nrow(main_local_subset)

summary_50 <- context_window_narrowing_summary[window_bp == 50]
summary_100 <- context_window_narrowing_summary[window_bp == 100]
summary_250 <- context_window_narrowing_summary[window_bp == 250]

report_lines <- c(
  "# Script 08B context proximity narrowing report",
  "",
  paste0("Run date: ", Sys.time()),
  paste0("Output directory: ", OUT_DIR),
  paste0("DuckDB written: ", duckdb_written),
  "",
  "## Purpose",
  "Script 08B narrows Script 08 genomic-context results using literature-informed proximity bands.",
  "The goal is to avoid treating the broad 5 kb neighborhood as the main biological context result.",
  "",
  "## Candidate positioning results",
  paste0("Total candidates evaluated: ", n_total),
  paste0("Terminator-compatible proximal candidates (0–50 bp, direction-aware): ", n_terminator,
         " (", round(100 * pct(n_terminator, n_total), 1), "%)"),
  paste0("Promoter-proximal compatible candidates (0–100 bp, direction-aware): ", n_promoter,
         " (", round(100 * pct(n_promoter, n_total), 1), "%)"),
  paste0("Local intergenic-neighborhood candidates (0–250 bp from a flanking boundary): ", n_local250,
         " (", round(100 * pct(n_local250, n_total), 1), "%)"),
  paste0("Main local context subset (Tier 1/2 + local <=250 bp + selected annotation context): ", n_main_local),
  "",
  "## Narrow context windows",
  if (nrow(summary_50) > 0) paste0("50 bp: ", summary_50$n_with_any_flagged_context, " candidates with any flagged context; ",
                                   summary_50$n_regulatory_or_transcription, " regulatory/transcription; ",
                                   summary_50$n_recombination_or_integrase, " recombination/integrase; ",
                                   summary_50$n_mobile_element, " mobile-element; ",
                                   summary_50$n_phage_or_prophage, " phage/prophage-like.") else "50 bp: no summary available.",
  if (nrow(summary_100) > 0) paste0("100 bp: ", summary_100$n_with_any_flagged_context, " candidates with any flagged context; ",
                                    summary_100$n_regulatory_or_transcription, " regulatory/transcription; ",
                                    summary_100$n_recombination_or_integrase, " recombination/integrase; ",
                                    summary_100$n_mobile_element, " mobile-element; ",
                                    summary_100$n_phage_or_prophage, " phage/prophage-like.") else "100 bp: no summary available.",
  if (nrow(summary_250) > 0) paste0("250 bp: ", summary_250$n_with_any_flagged_context, " candidates with any flagged context; ",
                                    summary_250$n_regulatory_or_transcription, " regulatory/transcription; ",
                                    summary_250$n_recombination_or_integrase, " recombination/integrase; ",
                                    summary_250$n_mobile_element, " mobile-element; ",
                                    summary_250$n_phage_or_prophage, " phage/prophage-like.") else "250 bp: no summary available.",
  "",
  "## Interpretation language",
  "- Use 'terminator-compatible' rather than 'terminator' unless experimentally validated.",
  "- Use 'promoter-proximal compatible' rather than claiming promoter function.",
  "- Use 'local intergenic neighborhood' or 'broader local neighborhood' for 250–500 bp context.",
  "- Treat 500–1000 bp as sensitivity-only.",
  "- Do not use 5 kb as the main manuscript-facing context window.",
  "- Phage/prophage-like context should remain exploratory unless it remains strong in the narrow windows.",
  "",
  "## Key outputs",
  "- candidate_hairpin_position_proximity_bands.csv",
  "- candidate_context_proximity_window_summary.csv",
  "- context_window_narrowing_summary.csv",
  "- family_context_proximity_window_summary.csv",
  "- context_category_by_narrow_window.csv",
  "- terminator_compatible_candidates_50bp.csv",
  "- promoter_proximal_candidates_100bp.csv",
  "- local_intergenic_neighborhood_candidates_250bp.csv",
  "- main_local_context_candidate_subset_250bp.csv",
  "- top_narrowed_context_candidates_for_manual_review.csv",
  "- top_narrowed_context_families_for_manual_review.csv"
)

writeLines(report_lines, file.path(REPORT_DIR, "08b_context_proximity_narrowing_report.md"))

# Also write run config.
run_config <- data.table(
  parameter = c(
    "project_dir", "output_root", "output_dir",
    "proximal_windows_bp", "broad_reference_window_bp",
    "terminology_50bp", "terminology_100bp", "terminology_250bp",
    "duckdb_written"
  ),
  value = c(
    PROJECT_DIR, OUTPUT_ROOT, OUT_DIR,
    paste(PROXIMAL_WINDOWS_BP, collapse = ";"),
    as.character(BROAD_REFERENCE_WINDOW_BP),
    "terminator-compatible proximal window",
    "proximal flanking-gene / promoter-proximal compatible window",
    "local intergenic neighborhood",
    as.character(duckdb_written)
  )
)

write_table(run_config, "08b_run_config.csv")

message2("Script 08B complete.")
message2("Output directory: ", OUT_DIR)
message2("Candidates evaluated: ", n_total)
message2("Terminator-compatible 0-50 bp candidates: ", n_terminator)
message2("Promoter-proximal compatible 0-100 bp candidates: ", n_promoter)
message2("Local <=250 bp candidates: ", n_local250)
message2("Main local context subset: ", n_main_local)
message2("Report: ", file.path(REPORT_DIR, "08b_context_proximity_narrowing_report.md"))
