#!/usr/bin/env Rscript

###############################################################################
# 09_elyP1_structure_context_prioritization.R
#
# Paper 1_thesis / Ely Caulobacter project
#
# Purpose:
#   Integrate the main evidence layers into a small, interpretation-ready
#   candidate set:
#
#     repeat recurrence
#     + predicted hairpin strength
#     + proximal genomic positioning
#     + narrow-window genomic context
#     + cross-genome support
#     + MSA QC where available
#
# This script is NOT a new discovery step. It does not rerun BLAST, hairpin
# scanning, context annotation, or MSA. It combines prior outputs into
# structure-context priority classes for manuscript review.
#
# Key interpretation:
#   "structure-context candidate" = a stronger computational candidate for
#   review and future validation.
#
# Do not interpret these outputs as validated terminators, validated regulatory
# elements, validated folded structures, or phage-host mechanisms.
#
# Inputs expected:
#   Script 06:
#     ranked_hairpin_repeat_candidates_all.csv
#   Script 08B:
#     candidate_hairpin_position_proximity_bands.csv
#     candidate_context_proximity_window_summary.csv
#     family_context_proximity_window_summary.csv
#     context_category_by_narrow_window.csv
#   Optional Script 07 / 08:
#     family_genomic_context_summary.csv
#     family_cross_genome_conservation_summary.csv
#     msa_alignment_metrics_by_family.csv
#     hairpin_window_msa_alignment_metrics_by_family.csv
#
# Outputs:
#   ~/Desktop/Ely/outputs_elyP1_paper1_thesis/09_structure_context_prioritization/
#
###############################################################################

rm(list = ls())

setwd("~/Desktop/Ely")

suppressPackageStartupMessages({
  library(data.table)
})

###############################################################################
# 0. Configuration
###############################################################################

PROJECT_DIR <- getwd()
OUTPUT_ROOT <- file.path(PROJECT_DIR, "outputs_elyP1_paper1_thesis")
OUT_DIR     <- file.path(OUTPUT_ROOT, "09_structure_context_prioritization")
TABLE_DIR   <- file.path(OUT_DIR, "tables")
REPORT_DIR  <- file.path(OUT_DIR, "reports")

for (d in c(OUT_DIR, TABLE_DIR, REPORT_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

TOP_N_CANDIDATES <- as.integer(Sys.getenv("ELYP1_09_TOP_N_CANDIDATES", "100"))
TOP_N_FAMILIES   <- as.integer(Sys.getenv("ELYP1_09_TOP_N_FAMILIES", "50"))
WRITE_DUCKDB     <- tolower(Sys.getenv("ELYP1_09_WRITE_DUCKDB", "true")) %in% c("true", "t", "1", "yes", "y")

# Structure thresholds.
MIN_STEM_SUPPORTED <- as.numeric(Sys.getenv("ELYP1_09_MIN_STEM_SUPPORTED", "8"))
MIN_STEM_STRICT    <- as.numeric(Sys.getenv("ELYP1_09_MIN_STEM_STRICT", "10"))
MIN_ARM_SUPPORTED  <- as.numeric(Sys.getenv("ELYP1_09_MIN_ARM_ID_SUPPORTED", "0.875"))
MIN_ARM_STRICT     <- as.numeric(Sys.getenv("ELYP1_09_MIN_ARM_ID_STRICT", "0.90"))
MAX_MISMATCH       <- as.numeric(Sys.getenv("ELYP1_09_MAX_MISMATCH", "1"))
GC_LOWER           <- as.numeric(Sys.getenv("ELYP1_09_GC_LOWER", "0.35"))
GC_UPPER           <- as.numeric(Sys.getenv("ELYP1_09_GC_UPPER", "0.75"))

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

ensure_col <- function(dt, col, value = NA) {
  if (!col %in% names(dt)) dt[, (col) := value]
  invisible(dt)
}

first_existing_col <- function(dt, candidates) {
  out <- intersect(candidates, names(dt))
  if (length(out) == 0) return(NA_character_)
  out[1]
}

normalize_candidate_tier <- function(x) {
  y <- tolower(as.character(x))
  fifelse(grepl("tier[_ -]*1|high", y), "Tier 1",
    fifelse(grepl("tier[_ -]*2|stringent", y), "Tier 2",
      fifelse(grepl("tier[_ -]*3|permissive", y), "Tier 3",
        fifelse(grepl("tier[_ -]*4|low", y), "Tier 4", "Unassigned")
      )
    )
  )
}

normalize_family_tier <- function(x) {
  y <- tolower(as.character(x))
  fifelse(grepl("tier[_ -]*1|high", y), "Family Tier 1",
    fifelse(grepl("tier[_ -]*2|stringent", y), "Family Tier 2",
      fifelse(grepl("tier[_ -]*3|permissive", y), "Family Tier 3",
        fifelse(grepl("tier[_ -]*4|low", y), "Family Tier 4", "Family unassigned")
      )
    )
  )
}

scale_0_10 <- function(x) {
  x <- safe_num(x, NA_real_)
  if (all(is.na(x))) return(rep(0, length(x)))
  rng <- range(x, na.rm = TRUE)
  if (!is.finite(rng[1]) || !is.finite(rng[2]) || rng[1] == rng[2]) {
    return(rep(5, length(x)))
  }
  10 * (x - rng[1]) / (rng[2] - rng[1])
}

write_table <- function(dt, filename) {
  if (is.null(dt)) dt <- data.table()
  if (!is.data.table(dt)) dt <- as.data.table(dt)
  fwrite(dt, file.path(TABLE_DIR, filename))
}

###############################################################################
# 2. Optional unzip + file finding
###############################################################################

unzip_if_present <- function(zip_name) {
  candidates <- c(file.path(PROJECT_DIR, zip_name), file.path("/mnt/data", zip_name))
  candidates <- candidates[file.exists(candidates)]
  if (length(candidates) == 0) return(invisible(FALSE))

  zip_path <- candidates[1]
  unzip_dir <- file.path(OUT_DIR, paste0("_auto_unzipped_", tools::file_path_sans_ext(basename(zip_name))))
  if (!dir.exists(unzip_dir) || length(list.files(unzip_dir, recursive = TRUE)) == 0) {
    dir.create(unzip_dir, recursive = TRUE, showWarnings = FALSE)
    message2("Unzipping optional package: ", zip_path)
    tryCatch(unzip(zip_path, exdir = unzip_dir), error = function(e) {
      message2("Could not unzip ", zip_name, ": ", e$message)
    })
  }
  invisible(TRUE)
}

# These are optional. The script also works if files already exist in output folders.
unzip_if_present("08b_context_proximity_narrowing.zip")
unzip_if_present("07_MSA_analyses.zip")
unzip_if_present("Archive.zip")

find_file <- function(filename) {
  search_roots <- unique(c(
    file.path(OUTPUT_ROOT, "09_structure_context_prioritization"),
    file.path(OUTPUT_ROOT, "08b_context_proximity_narrowing"),
    file.path(OUTPUT_ROOT, "08_genomic_context"),
    file.path(OUTPUT_ROOT, "07_cross_genome_conservation_alignment"),
    file.path(OUTPUT_ROOT, "06_filter_rank_hairpin_repeat_candidates"),
    file.path(OUTPUT_ROOT, "05_hairpin_candidates"),
    OUT_DIR,
    OUTPUT_ROOT,
    PROJECT_DIR,
    "/mnt/data"
  ))

  auto_dirs <- list.files(OUT_DIR, pattern = "^_auto_unzipped_", full.names = TRUE)
  search_roots <- unique(c(auto_dirs, search_roots))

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

###############################################################################
# 3. Load inputs
###############################################################################

ranked_candidates <- read_required("ranked_hairpin_repeat_candidates_all.csv")
candidate_position <- read_required("candidate_hairpin_position_proximity_bands.csv")
candidate_window <- read_required("candidate_context_proximity_window_summary.csv")
family_window <- read_optional("family_context_proximity_window_summary.csv")
context_category_by_window <- read_optional("context_category_by_narrow_window.csv")

family_context <- read_optional("family_genomic_context_summary.csv")
family_cross <- read_optional("family_cross_genome_conservation_summary.csv")
msa_whole <- read_optional("msa_alignment_metrics_by_family.csv")
msa_hairpin <- read_optional("hairpin_window_msa_alignment_metrics_by_family.csv")

# Harmonize family IDs.
for (nm in c("ranked_candidates", "candidate_position", "candidate_window", "family_window",
             "family_context", "family_cross", "msa_whole", "msa_hairpin")) {
  dt <- get(nm)
  if (nrow(dt) > 0 && !"repeat_family_id" %in% names(dt) && "primary_repeat_family_id" %in% names(dt)) {
    setnames(dt, "primary_repeat_family_id", "repeat_family_id")
  }
  assign(nm, dt)
}

###############################################################################
# 4. Candidate evidence table
###############################################################################

# Start from 08B candidate position table because it has the best proximity fields.
candidate_core <- copy(candidate_position)

# Merge selected ranked candidate fields if they are absent or more complete.
rank_keep <- intersect(names(ranked_candidates), c(
  "repeat_candidate_id", "repeat_family_id", "genome_id", "intergenic_id",
  "candidate_priority_tier", "candidate_priority_score",
  "candidate_rank_overall", "candidate_rank_within_family", "candidate_rank_within_genome",
  "any_stringent_hairpin", "any_permissive_hairpin",
  "best_stem_bp", "best_loop_bp", "best_mismatches", "best_arm_identity",
  "best_stem_gc_fraction", "best_hairpin_score", "best_low_complexity_flag",
  "scan_truncated", "n_cross_genome_partner_genomes", "best_bitscore", "best_pident",
  "sensitivity_high_confidence_combined", "sensitivity_tier1_or_tier2"
))
rank_small <- unique(ranked_candidates[, ..rank_keep])
candidate_core <- merge(candidate_core, rank_small, by = "repeat_candidate_id", all.x = TRUE, suffixes = c("", "_ranked"))

# Coalesce duplicate columns from ranked table.
coalesce_pair <- function(dt, base, alt) {
  if (base %in% names(dt) && alt %in% names(dt)) {
    dt[is.na(get(base)) | get(base) == "", (base) := get(alt)]
    dt[, (alt) := NULL]
  } else if (!base %in% names(dt) && alt %in% names(dt)) {
    setnames(dt, alt, base)
  }
  invisible(dt)
}

for (base in c("repeat_family_id", "genome_id", "intergenic_id", "candidate_priority_tier",
               "candidate_priority_score", "scan_truncated", "n_cross_genome_partner_genomes")) {
  coalesce_pair(candidate_core, base, paste0(base, "_ranked"))
}

# Merge 50, 100, 250, 500, 1000 bp context flags.
make_window_wide <- function(dt, w) {
  if (nrow(dt) == 0) return(data.table())
  tmp <- copy(dt[window_bp == w])
  if (nrow(tmp) == 0) return(data.table())

  keep <- intersect(names(tmp), c(
    "repeat_candidate_id", "n_context_features_in_window", "n_flagged_context_features_in_window",
    "nearest_feature_in_window_bp",
    "any_regulatory_or_transcription",
    "any_recombination_or_integrase",
    "any_mobile_element",
    "any_phage_or_prophage",
    "any_defense_or_stress",
    "any_transport_or_membrane",
    "any_signaling_or_motility",
    "any_hypothetical",
    "any_rna_feature",
    "any_repeat_region_annotation",
    "any_selected_local_context"
  ))

  tmp <- tmp[, ..keep]
  rename <- setdiff(names(tmp), "repeat_candidate_id")
  setnames(tmp, rename, paste0("ctx", w, "_", rename))
  unique(tmp)
}

for (w in c(50L, 100L, 250L, 500L, 1000L)) {
  ww <- make_window_wide(candidate_window, w)
  if (nrow(ww) > 0) {
    candidate_core <- merge(candidate_core, ww, by = "repeat_candidate_id", all.x = TRUE)
  }
}

# Add family-level context/conservation fields where available.
family_small_list <- list()

if (nrow(family_context) > 0 && "repeat_family_id" %in% names(family_context)) {
  keep <- intersect(names(family_context), c(
    "repeat_family_id", "family_priority_tier", "family_priority_score",
    "best_candidate_priority_score", "best_hairpin_score",
    "has_direct_cross_genome_support", "has_strong_cross_genome_support",
    "total_genomes_with_direct_support", "conservation_support_class",
    "conservation_alignment_score"
  ))
  family_small_list[[length(family_small_list) + 1]] <- unique(family_context[, ..keep])
}

if (nrow(family_cross) > 0 && "repeat_family_id" %in% names(family_cross)) {
  keep <- intersect(names(family_cross), c(
    "repeat_family_id", "has_direct_cross_genome_support", "has_strong_cross_genome_support",
    "total_genomes_with_direct_support", "conservation_support_class",
    "conservation_alignment_score",
    "n_candidates_with_direct_cross_support", "n_candidates_with_strong_cross_support"
  ))
  family_small_list[[length(family_small_list) + 1]] <- unique(family_cross[, ..keep])
}

if (nrow(msa_whole) > 0 && "repeat_family_id" %in% names(msa_whole)) {
  if (!"pairwise_identity_mean" %in% names(msa_whole) && "pairwise_identity_median" %in% names(msa_whole)) {
    msa_whole[, pairwise_identity_mean := safe_num(pairwise_identity_median)]
  }
  keep <- intersect(names(msa_whole), c(
    "repeat_family_id", "msa_status", "n_genomes_input",
    "alignment_n_sequences", "pairwise_identity_mean", "pairwise_identity_median"
  ))
  tmp <- unique(msa_whole[, ..keep])
  setnames(tmp, setdiff(names(tmp), "repeat_family_id"), paste0("whole_msa_", setdiff(names(tmp), "repeat_family_id")))
  family_small_list[[length(family_small_list) + 1]] <- tmp
}

if (nrow(msa_hairpin) > 0 && "repeat_family_id" %in% names(msa_hairpin)) {
  if (!"pairwise_identity_mean" %in% names(msa_hairpin) && "pairwise_identity_median" %in% names(msa_hairpin)) {
    msa_hairpin[, pairwise_identity_mean := safe_num(pairwise_identity_median)]
  }
  keep <- intersect(names(msa_hairpin), c(
    "repeat_family_id", "msa_status", "n_genomes_input",
    "alignment_n_sequences", "pairwise_identity_mean", "pairwise_identity_median"
  ))
  tmp <- unique(msa_hairpin[, ..keep])
  setnames(tmp, setdiff(names(tmp), "repeat_family_id"), paste0("hairpin_msa_", setdiff(names(tmp), "repeat_family_id")))
  family_small_list[[length(family_small_list) + 1]] <- tmp
}

if (length(family_small_list) > 0) {
  family_small <- Reduce(function(x, y) merge(x, y, by = "repeat_family_id", all = TRUE), family_small_list)
  candidate_core <- merge(candidate_core, family_small, by = "repeat_family_id", all.x = TRUE)
}

###############################################################################
# 5. Clean evidence fields and define structure flags
###############################################################################

# Ensure needed columns exist.
for (cc in c("candidate_priority_tier", "family_priority_tier", "positioning_interpretation")) ensure_col(candidate_core, cc, NA_character_)
for (cc in c("candidate_priority_score", "stem_bp", "loop_bp", "mismatches", "arm_identity",
             "stem_gc_fraction", "hairpin_score", "best_stem_bp", "best_loop_bp",
             "best_mismatches", "best_arm_identity", "best_stem_gc_fraction",
             "best_hairpin_score", "n_cross_genome_partner_genomes")) {
  ensure_col(candidate_core, cc, NA_real_)
}
for (cc in c("strict_hairpin", "permissive_hairpin", "stringent_hairpin",
             "any_stringent_hairpin", "any_permissive_hairpin",
             "low_complexity_flag", "best_low_complexity_flag", "scan_truncated",
             "terminator_compatible_50bp", "promoter_proximal_compatible_100bp",
             "proximal_flanking_gene_100bp", "local_intergenic_neighborhood_250bp",
             "broader_local_neighborhood_500bp", "sensitivity_neighborhood_1000bp")) {
  ensure_col(candidate_core, cc, FALSE)
}

# Coalesce structure metrics.
candidate_core[, stem_bp_final := fifelse(!is.na(safe_num(stem_bp)), safe_num(stem_bp), safe_num(best_stem_bp))]
candidate_core[, loop_bp_final := fifelse(!is.na(safe_num(loop_bp)), safe_num(loop_bp), safe_num(best_loop_bp))]
candidate_core[, mismatches_final := fifelse(!is.na(safe_num(mismatches)), safe_num(mismatches), safe_num(best_mismatches))]
candidate_core[, arm_identity_final := fifelse(!is.na(safe_num(arm_identity)), safe_num(arm_identity), safe_num(best_arm_identity))]
candidate_core[, stem_gc_fraction_final := fifelse(!is.na(safe_num(stem_gc_fraction)), safe_num(stem_gc_fraction), safe_num(best_stem_gc_fraction))]
candidate_core[, hairpin_score_final := fifelse(!is.na(safe_num(hairpin_score)), safe_num(hairpin_score), safe_num(best_hairpin_score))]

candidate_core[, candidate_tier_clean := normalize_candidate_tier(candidate_priority_tier)]
candidate_core[, family_tier_clean := normalize_family_tier(family_priority_tier)]

candidate_core[, stringent_hairpin_final :=
                 safe_logical(stringent_hairpin) |
                 safe_logical(any_stringent_hairpin)]
candidate_core[, permissive_hairpin_final :=
                 safe_logical(permissive_hairpin) |
                 safe_logical(any_permissive_hairpin) |
                 stringent_hairpin_final]
candidate_core[, low_complexity_final :=
                 safe_logical(low_complexity_flag) |
                 safe_logical(best_low_complexity_flag)]
candidate_core[, scan_truncated_final := safe_logical(scan_truncated)]

candidate_core[, long_stem_supported := stem_bp_final >= MIN_STEM_SUPPORTED]
candidate_core[, long_stem_strict := stem_bp_final >= MIN_STEM_STRICT]
candidate_core[, high_identity_supported := arm_identity_final >= MIN_ARM_SUPPORTED]
candidate_core[, high_identity_strict := arm_identity_final >= MIN_ARM_STRICT]
candidate_core[, low_mismatch := mismatches_final <= MAX_MISMATCH]
candidate_core[, zero_mismatch := mismatches_final == 0]
candidate_core[, gc_guarded := stem_gc_fraction_final >= GC_LOWER & stem_gc_fraction_final <= GC_UPPER]
candidate_core[, non_low_complexity := !low_complexity_final]
candidate_core[, non_truncated := !scan_truncated_final]

# Context flags from narrow windows.
for (w in c(50L, 100L, 250L, 500L, 1000L)) {
  prefix <- paste0("ctx", w, "_")
  for (flag in c("any_regulatory_or_transcription", "any_recombination_or_integrase",
                 "any_mobile_element", "any_phage_or_prophage", "any_defense_or_stress",
                 "any_transport_or_membrane", "any_signaling_or_motility", "any_hypothetical",
                 "any_rna_feature", "any_repeat_region_annotation", "any_selected_local_context")) {
    col <- paste0(prefix, flag)
    ensure_col(candidate_core, col, FALSE)
    candidate_core[, (col) := safe_logical(get(col))]
  }
  for (numcol in c("n_context_features_in_window", "n_flagged_context_features_in_window")) {
    col <- paste0(prefix, numcol)
    ensure_col(candidate_core, col, 0L)
    candidate_core[, (col) := safe_int(get(col), 0L)]
  }
}

candidate_core[, terminator_compatible_50bp := safe_logical(terminator_compatible_50bp)]
candidate_core[, promoter_proximal_compatible_100bp := safe_logical(promoter_proximal_compatible_100bp)]
candidate_core[, proximal_flanking_gene_100bp := safe_logical(proximal_flanking_gene_100bp)]
candidate_core[, local_intergenic_neighborhood_250bp := safe_logical(local_intergenic_neighborhood_250bp)]
candidate_core[, broader_local_neighborhood_500bp := safe_logical(broader_local_neighborhood_500bp)]
candidate_core[, sensitivity_neighborhood_1000bp := safe_logical(sensitivity_neighborhood_1000bp)]

candidate_core[, structure_supported :=
                 candidate_tier_clean %in% c("Tier 1", "Tier 2") &
                 stringent_hairpin_final &
                 long_stem_supported &
                 high_identity_supported &
                 low_mismatch &
                 non_low_complexity]

candidate_core[, structure_strict :=
                 candidate_tier_clean %in% c("Tier 1", "Tier 2") &
                 stringent_hairpin_final &
                 long_stem_strict &
                 high_identity_strict &
                 low_mismatch &
                 gc_guarded &
                 non_low_complexity &
                 non_truncated]

###############################################################################
# 6. Structure-context classes
###############################################################################

candidate_core[, class_A_structure_position :=
                 structure_strict &
                 proximal_flanking_gene_100bp]

candidate_core[, class_B_terminator_compatible :=
                 structure_supported &
                 terminator_compatible_50bp]

candidate_core[, class_C_regulatory_proximal :=
                 structure_supported &
                 (promoter_proximal_compatible_100bp |
                    ctx250_any_regulatory_or_transcription)]

candidate_core[, class_D_genome_plasticity_context :=
                 structure_supported &
                 (ctx250_any_recombination_or_integrase |
                    ctx250_any_mobile_element)]

candidate_core[, class_E_exploratory_phage_prophage :=
                 structure_supported &
                 ctx250_any_phage_or_prophage]

candidate_core[, main_interpretation_ready :=
                 structure_supported &
                 local_intergenic_neighborhood_250bp &
                 (terminator_compatible_50bp |
                    promoter_proximal_compatible_100bp |
                    ctx250_any_regulatory_or_transcription |
                    ctx250_any_recombination_or_integrase |
                    ctx250_any_mobile_element |
                    ctx250_any_defense_or_stress |
                    ctx250_any_rna_feature)]

###############################################################################
# 7. Scores and final priority tiers
###############################################################################

# Family/conservation flags.
for (cc in c("has_direct_cross_genome_support", "has_strong_cross_genome_support")) {
  ensure_col(candidate_core, cc, FALSE)
  candidate_core[, (cc) := safe_logical(get(cc))]
}
ensure_col(candidate_core, "total_genomes_with_direct_support", 0L)
candidate_core[, total_genomes_with_direct_support := safe_int(total_genomes_with_direct_support, 0L)]

# If family-level fields are absent, fall back to candidate-level cross-genome partner count.
candidate_core[, cross_genome_support_count :=
                 pmax(safe_num(total_genomes_with_direct_support, 0),
                      safe_num(n_cross_genome_partner_genomes, 0),
                      na.rm = TRUE)]

# MSA fields.
ensure_col(candidate_core, "whole_msa_pairwise_identity_mean", NA_real_)
ensure_col(candidate_core, "hairpin_msa_pairwise_identity_mean", NA_real_)
ensure_col(candidate_core, "whole_msa_msa_status", NA_character_)
ensure_col(candidate_core, "hairpin_msa_msa_status", NA_character_)

candidate_core[, whole_msa_identity := safe_num(whole_msa_pairwise_identity_mean, NA_real_)]
candidate_core[, hairpin_msa_identity := safe_num(hairpin_msa_pairwise_identity_mean, NA_real_)]
candidate_core[, whole_msa_pass := toupper(as.character(whole_msa_msa_status)) == "PASS"]
candidate_core[, hairpin_msa_pass := toupper(as.character(hairpin_msa_msa_status)) == "PASS"]
candidate_core[is.na(whole_msa_pass), whole_msa_pass := FALSE]
candidate_core[is.na(hairpin_msa_pass), hairpin_msa_pass := FALSE]

# Component scores.
candidate_core[, score_candidate_rank := scale_0_10(candidate_priority_score)]

candidate_core[, score_structure := 0]
candidate_core[, score_structure := score_structure +
                 fifelse(stringent_hairpin_final, 8, 0) +
                 fifelse(long_stem_supported, 4, 0) +
                 fifelse(long_stem_strict, 3, 0) +
                 fifelse(high_identity_supported, 4, 0) +
                 fifelse(high_identity_strict, 3, 0) +
                 fifelse(low_mismatch, 4, 0) +
                 fifelse(zero_mismatch, 2, 0) +
                 fifelse(gc_guarded, 3, 0) +
                 fifelse(non_low_complexity, 2, 0) +
                 fifelse(non_truncated, 2, 0)]

candidate_core[, score_position := 0]
candidate_core[, score_position := score_position +
                 fifelse(terminator_compatible_50bp, 12, 0) +
                 fifelse(promoter_proximal_compatible_100bp, 8, 0) +
                 fifelse(proximal_flanking_gene_100bp, 5, 0) +
                 fifelse(local_intergenic_neighborhood_250bp, 3, 0) +
                 fifelse(broader_local_neighborhood_500bp, 1, 0)]

candidate_core[, score_context := 0]
candidate_core[, score_context := score_context +
                 fifelse(ctx250_any_regulatory_or_transcription, 5, 0) +
                 fifelse(ctx250_any_recombination_or_integrase, 5, 0) +
                 fifelse(ctx250_any_mobile_element, 4, 0) +
                 fifelse(ctx250_any_defense_or_stress, 3, 0) +
                 fifelse(ctx250_any_rna_feature, 3, 0) +
                 fifelse(ctx250_any_transport_or_membrane, 2, 0) +
                 fifelse(ctx250_any_signaling_or_motility, 2, 0) +
                 fifelse(ctx250_any_phage_or_prophage, 1, 0)]

candidate_core[, score_conservation := 0]
candidate_core[, score_conservation := score_conservation +
                 pmin(cross_genome_support_count, 6) * 1.5 +
                 fifelse(has_direct_cross_genome_support, 3, 0) +
                 fifelse(has_strong_cross_genome_support, 4, 0) +
                 fifelse(whole_msa_pass, 2, 0) +
                 fifelse(hairpin_msa_pass, 1, 0) +
                 fifelse(!is.na(whole_msa_identity), pmin(whole_msa_identity * 5, 5), 0) +
                 fifelse(!is.na(hairpin_msa_identity), pmin(hairpin_msa_identity * 3, 3), 0)]

candidate_core[, structure_context_priority_score :=
                 score_candidate_rank +
                 score_structure +
                 score_position +
                 score_context +
                 score_conservation]

candidate_core[, structure_context_priority_tier := fifelse(
  (class_A_structure_position | class_B_terminator_compatible) &
    main_interpretation_ready &
    structure_context_priority_score >= quantile(structure_context_priority_score, 0.75, na.rm = TRUE),
  "SC_Tier_1_structure_position_priority",
  fifelse(
    main_interpretation_ready,
    "SC_Tier_2_interpretation_ready",
    fifelse(
      structure_supported | class_C_regulatory_proximal | class_D_genome_plasticity_context,
      "SC_Tier_3_supported_context_candidate",
      "SC_Tier_4_background_or_distal_candidate"
    )
  )
)]

candidate_core[, interpretation_label := fifelse(
  class_B_terminator_compatible,
  "terminator-compatible structure-position candidate",
  fifelse(
    class_C_regulatory_proximal,
    "regulatory-proximal structure-context candidate",
    fifelse(
      class_D_genome_plasticity_context,
      "genome-plasticity-proximal structure-context candidate",
      fifelse(
        class_E_exploratory_phage_prophage,
        "exploratory phage/prophage-adjacent structure-context candidate",
        fifelse(
          class_A_structure_position,
          "structure-position candidate",
          "lower-priority or distal structure-context candidate"
        )
      )
    )
  )
)]

# Rank candidates.
candidate_core[, score_order_tmp := safe_num(structure_context_priority_score, 0)]
candidate_core[, boundary_order_tmp := safe_num(nearest_flanking_boundary_bp, 999999)]
setorder(candidate_core, -score_order_tmp, boundary_order_tmp)
candidate_core[, structure_context_rank_overall := .I]
candidate_core[, structure_context_rank_within_family := seq_len(.N), by = repeat_family_id]
candidate_core[, c("score_order_tmp", "boundary_order_tmp") := NULL]

write_table(candidate_core, "candidate_structure_context_prioritization_all.csv")

###############################################################################
# 8. Candidate class membership and subsets
###############################################################################

class_definitions <- data.table(
  class_id = c(
    "A_structure_position",
    "B_terminator_compatible",
    "C_regulatory_proximal",
    "D_genome_plasticity_context",
    "E_exploratory_phage_prophage"
  ),
  class_label = c(
    "Structure-position candidates",
    "Terminator-compatible candidates",
    "Regulatory-proximal candidates",
    "Genome-plasticity context candidates",
    "Exploratory phage/prophage-adjacent candidates"
  ),
  rule_summary = c(
    "Strict structure support plus <=100 bp flanking-gene proximity",
    "Supported structure plus direction-aware 0-50 bp terminator-compatible positioning",
    "Supported structure plus promoter-proximal positioning or regulatory/transcription context within 250 bp",
    "Supported structure plus recombination/integrase or mobile-element context within 250 bp",
    "Supported structure plus phage/prophage-like context within 250 bp"
  ),
  interpretation = c(
    "Strong computational candidate for review",
    "Terminator-compatible, not a validated terminator",
    "Regulatory-proximal, not a validated promoter/regulatory element",
    "Genome-plasticity-proximal, not a recombination mechanism",
    "Exploratory subset, not a phage-host mechanism"
  )
)

write_table(class_definitions, "structure_context_class_definitions.csv")

class_cols <- c(
  "class_A_structure_position",
  "class_B_terminator_compatible",
  "class_C_regulatory_proximal",
  "class_D_genome_plasticity_context",
  "class_E_exploratory_phage_prophage"
)

candidate_class_long <- melt(
  candidate_core,
  id.vars = intersect(names(candidate_core), c(
    "repeat_candidate_id", "repeat_family_id", "genome_id",
    "candidate_tier_clean", "structure_context_priority_tier",
    "structure_context_priority_score", "structure_context_rank_overall"
  )),
  measure.vars = class_cols,
  variable.name = "class_variable",
  value.name = "class_member"
)

candidate_class_long <- candidate_class_long[class_member %in% TRUE]
candidate_class_long[, class_id := sub("^class_", "", class_variable)]
candidate_class_long <- merge(candidate_class_long, class_definitions, by = "class_id", all.x = TRUE)

write_table(candidate_class_long, "candidate_structure_context_class_membership_long.csv")

candidate_class_summary <- candidate_class_long[, .(
  n_candidates = uniqueN(repeat_candidate_id),
  n_families = uniqueN(repeat_family_id),
  n_genomes = uniqueN(genome_id),
  median_priority_score = median(structure_context_priority_score, na.rm = TRUE),
  top_candidate_score = max(structure_context_priority_score, na.rm = TRUE)
), by = .(class_id, class_label, interpretation)]

setorder(candidate_class_summary, class_id)
write_table(candidate_class_summary, "candidate_structure_context_class_summary.csv")

# Manuscript-facing candidate subsets.
top_structure_context_candidates <- candidate_core[seq_len(min(.N, TOP_N_CANDIDATES))]
tier1_2_candidates <- candidate_core[structure_context_priority_tier %in% c(
  "SC_Tier_1_structure_position_priority",
  "SC_Tier_2_interpretation_ready"
)]

terminator_subset <- candidate_core[class_B_terminator_compatible %in% TRUE]
regulatory_subset <- candidate_core[class_C_regulatory_proximal %in% TRUE]
genome_plasticity_subset <- candidate_core[class_D_genome_plasticity_context %in% TRUE]
phage_subset <- candidate_core[class_E_exploratory_phage_prophage %in% TRUE]

write_table(top_structure_context_candidates, "top_structure_context_candidates_for_manual_review.csv")
write_table(tier1_2_candidates, "structure_context_tier1_2_candidates.csv")
write_table(terminator_subset, "terminator_compatible_structure_position_candidates.csv")
write_table(regulatory_subset, "regulatory_proximal_structure_context_candidates.csv")
write_table(genome_plasticity_subset, "genome_plasticity_context_candidates.csv")
write_table(phage_subset, "exploratory_phage_prophage_adjacent_candidates.csv")

###############################################################################
# 9. Family-level prioritization
###############################################################################

family_priority <- candidate_core[, .(
  n_candidates = .N,
  n_genomes = uniqueN(genome_id),
  n_sc_tier1 = sum(structure_context_priority_tier == "SC_Tier_1_structure_position_priority", na.rm = TRUE),
  n_sc_tier2 = sum(structure_context_priority_tier == "SC_Tier_2_interpretation_ready", na.rm = TRUE),
  n_main_interpretation_ready = sum(main_interpretation_ready, na.rm = TRUE),
  n_structure_supported = sum(structure_supported, na.rm = TRUE),
  n_structure_strict = sum(structure_strict, na.rm = TRUE),
  n_class_A_structure_position = sum(class_A_structure_position, na.rm = TRUE),
  n_class_B_terminator_compatible = sum(class_B_terminator_compatible, na.rm = TRUE),
  n_class_C_regulatory_proximal = sum(class_C_regulatory_proximal, na.rm = TRUE),
  n_class_D_genome_plasticity_context = sum(class_D_genome_plasticity_context, na.rm = TRUE),
  n_class_E_exploratory_phage_prophage = sum(class_E_exploratory_phage_prophage, na.rm = TRUE),
  best_structure_context_priority_score = max(structure_context_priority_score, na.rm = TRUE),
  median_structure_context_priority_score = median(structure_context_priority_score, na.rm = TRUE),
  top_repeat_candidate_id = repeat_candidate_id[which.max(structure_context_priority_score)],
  top_genome_id = genome_id[which.max(structure_context_priority_score)],
  top_interpretation_label = interpretation_label[which.max(structure_context_priority_score)],
  any_direct_cross_genome_support = any(has_direct_cross_genome_support, na.rm = TRUE),
  any_strong_cross_genome_support = any(has_strong_cross_genome_support, na.rm = TRUE),
  max_cross_genome_support_count = max(cross_genome_support_count, na.rm = TRUE),
  best_whole_msa_identity = suppressWarnings(max(whole_msa_identity, na.rm = TRUE)),
  best_hairpin_msa_identity = suppressWarnings(max(hairpin_msa_identity, na.rm = TRUE))
), by = repeat_family_id]

family_priority[is.infinite(best_whole_msa_identity), best_whole_msa_identity := NA_real_]
family_priority[is.infinite(best_hairpin_msa_identity), best_hairpin_msa_identity := NA_real_]

family_priority[, family_structure_context_score :=
                  best_structure_context_priority_score +
                  n_sc_tier1 * 3 +
                  n_sc_tier2 * 1.5 +
                  n_class_B_terminator_compatible * 1 +
                  n_class_C_regulatory_proximal * 0.75 +
                  n_class_D_genome_plasticity_context * 0.75 +
                  pmin(max_cross_genome_support_count, 6)]

family_priority[, family_structure_context_tier := fifelse(
  n_sc_tier1 > 0 & (n_class_B_terminator_compatible > 0 | n_class_A_structure_position > 0),
  "Family_SC_Tier_1_structure_position_priority",
  fifelse(
    n_main_interpretation_ready > 0,
    "Family_SC_Tier_2_interpretation_ready",
    fifelse(
      n_structure_supported > 0,
      "Family_SC_Tier_3_supported_context_family",
      "Family_SC_Tier_4_background_family"
    )
  )
)]

family_priority[, family_order_tmp := safe_num(family_structure_context_score, 0)]
setorder(family_priority, -family_order_tmp)
family_priority[, family_structure_context_rank := .I]
family_priority[, family_order_tmp := NULL]

top_structure_context_families <- family_priority[seq_len(min(.N, TOP_N_FAMILIES))]

write_table(family_priority, "family_structure_context_prioritization_all.csv")
write_table(top_structure_context_families, "top_structure_context_families_for_manual_review.csv")

# Family class summary.
family_class_summary <- rbindlist(lapply(class_cols, function(cc) {
  data.table(
    class_variable = cc,
    n_families = uniqueN(candidate_core[get(cc) %in% TRUE, repeat_family_id]),
    n_candidates = uniqueN(candidate_core[get(cc) %in% TRUE, repeat_candidate_id])
  )
}), fill = TRUE)

family_class_summary[, class_id := sub("^class_", "", class_variable)]
family_class_summary <- merge(family_class_summary, class_definitions, by = "class_id", all.x = TRUE)
write_table(family_class_summary, "family_structure_context_class_summary.csv")

###############################################################################
# 10. Tier summaries and evidence matrices
###############################################################################

candidate_priority_tier_summary <- candidate_core[, .(
  n_candidates = .N,
  n_families = uniqueN(repeat_family_id),
  n_genomes = uniqueN(genome_id),
  n_terminator_compatible = sum(class_B_terminator_compatible, na.rm = TRUE),
  n_regulatory_proximal = sum(class_C_regulatory_proximal, na.rm = TRUE),
  n_genome_plasticity_context = sum(class_D_genome_plasticity_context, na.rm = TRUE),
  n_exploratory_phage_prophage = sum(class_E_exploratory_phage_prophage, na.rm = TRUE),
  median_priority_score = median(structure_context_priority_score, na.rm = TRUE),
  max_priority_score = max(structure_context_priority_score, na.rm = TRUE)
), by = structure_context_priority_tier]

setorder(candidate_priority_tier_summary, structure_context_priority_tier)
write_table(candidate_priority_tier_summary, "structure_context_priority_tier_summary.csv")

family_priority_tier_summary <- family_priority[, .(
  n_families = .N,
  n_candidates = sum(n_candidates, na.rm = TRUE),
  n_sc_tier1_candidates = sum(n_sc_tier1, na.rm = TRUE),
  n_sc_tier2_candidates = sum(n_sc_tier2, na.rm = TRUE),
  median_family_score = median(family_structure_context_score, na.rm = TRUE),
  max_family_score = max(family_structure_context_score, na.rm = TRUE)
), by = family_structure_context_tier]

setorder(family_priority_tier_summary, family_structure_context_tier)
write_table(family_priority_tier_summary, "family_structure_context_priority_tier_summary.csv")

# Compact evidence matrix for top candidates.
evidence_cols <- c(
  "repeat_candidate_id", "repeat_family_id", "genome_id",
  "structure_context_rank_overall", "structure_context_priority_tier",
  "structure_context_priority_score",
  "structure_supported", "structure_strict",
  "stringent_hairpin_final", "stem_bp_final", "arm_identity_final", "mismatches_final",
  "terminator_compatible_50bp", "promoter_proximal_compatible_100bp",
  "local_intergenic_neighborhood_250bp",
  "ctx250_any_regulatory_or_transcription",
  "ctx250_any_recombination_or_integrase",
  "ctx250_any_mobile_element",
  "ctx250_any_phage_or_prophage",
  "has_strong_cross_genome_support",
  "whole_msa_pass",
  "hairpin_msa_pass",
  "interpretation_label"
)

evidence_cols <- intersect(evidence_cols, names(candidate_core))
candidate_evidence_matrix_top <- candidate_core[seq_len(min(.N, TOP_N_CANDIDATES)), ..evidence_cols]
write_table(candidate_evidence_matrix_top, "top_candidate_evidence_matrix.csv")

###############################################################################
# 11. Optional DuckDB output
###############################################################################

duckdb_written <- FALSE
if (WRITE_DUCKDB && requireNamespace("DBI", quietly = TRUE) && requireNamespace("duckdb", quietly = TRUE)) {
  db_path <- file.path(OUT_DIR, "09_structure_context_prioritization.duckdb")
  if (file.exists(db_path)) file.remove(db_path)
  con <- DBI::dbConnect(duckdb::duckdb(), dbdir = db_path, read_only = FALSE)
  on.exit(try(DBI::dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)

  safe_db_write <- function(name, value) {
    if (is.null(value)) value <- data.table()
    if (!is.data.table(value)) value <- as.data.table(value)
    if (ncol(value) == 0) value <- data.table(empty_table_placeholder = character())
    DBI::dbWriteTable(con, name, as.data.frame(value), overwrite = TRUE)
  }

  safe_db_write("candidate_structure_context_prioritization_all", candidate_core)
  safe_db_write("candidate_structure_context_class_membership_long", candidate_class_long)
  safe_db_write("candidate_structure_context_class_summary", candidate_class_summary)
  safe_db_write("family_structure_context_prioritization_all", family_priority)
  safe_db_write("family_structure_context_class_summary", family_class_summary)
  safe_db_write("top_structure_context_candidates_for_manual_review", top_structure_context_candidates)
  safe_db_write("top_structure_context_families_for_manual_review", top_structure_context_families)
  safe_db_write("structure_context_priority_tier_summary", candidate_priority_tier_summary)
  duckdb_written <- TRUE
}

###############################################################################
# 12. Report and run config
###############################################################################

n_total <- nrow(candidate_core)
n_main <- sum(candidate_core$main_interpretation_ready, na.rm = TRUE)
n_sc1 <- sum(candidate_core$structure_context_priority_tier == "SC_Tier_1_structure_position_priority", na.rm = TRUE)
n_sc2 <- sum(candidate_core$structure_context_priority_tier == "SC_Tier_2_interpretation_ready", na.rm = TRUE)

class_line <- function(class_id_value) {
  # data.table does not support tidy-eval syntax like !!class_id.
  # Use a different argument name and compare explicitly.
  if (nrow(candidate_class_summary) == 0 || !"class_id" %in% names(candidate_class_summary)) {
    return(paste0(class_id_value, ": 0 candidates."))
  }
  row <- candidate_class_summary[class_id == class_id_value]
  if (nrow(row) == 0) return(paste0(class_id_value, ": 0 candidates."))
  paste0(row$class_label[1], ": ", row$n_candidates[1], " candidates across ", row$n_families[1], " families.")
}

report_lines <- c(
  "# Script 09 structure-context prioritization report",
  "",
  paste0("Run date: ", Sys.time()),
  paste0("Output directory: ", OUT_DIR),
  paste0("DuckDB written: ", duckdb_written),
  "",
  "## Purpose",
  "Script 09 integrates recurrence, predicted hairpin structure, proximal positioning, narrow genomic context, cross-genome support, and MSA QC into interpretation-ready candidate priorities.",
  "It does not validate structure or function.",
  "",
  "## Main counts",
  paste0("Total candidates evaluated: ", n_total),
  paste0("Main interpretation-ready candidates: ", n_main, " (", round(100 * pct(n_main, n_total), 1), "%)"),
  paste0("SC Tier 1 structure-position priority candidates: ", n_sc1),
  paste0("SC Tier 2 interpretation-ready candidates: ", n_sc2),
  "",
  "## Structure-context classes",
  class_line("A_structure_position"),
  class_line("B_terminator_compatible"),
  class_line("C_regulatory_proximal"),
  class_line("D_genome_plasticity_context"),
  class_line("E_exploratory_phage_prophage"),
  "",
  "## Interpretation language",
  "- Use 'structure-context candidate' or 'structure-position candidate'.",
  "- Use 'terminator-compatible', not 'terminator'.",
  "- Use 'regulatory-proximal', not 'regulatory element'.",
  "- Use 'genome-plasticity-proximal', not 'recombination mechanism'.",
  "- Use 'exploratory phage/prophage-adjacent subset', not 'phage-host mechanism'.",
  "",
  "## Key outputs",
  "- candidate_structure_context_prioritization_all.csv",
  "- top_structure_context_candidates_for_manual_review.csv",
  "- family_structure_context_prioritization_all.csv",
  "- top_structure_context_families_for_manual_review.csv",
  "- candidate_structure_context_class_summary.csv",
  "- structure_context_priority_tier_summary.csv",
  "- terminator_compatible_structure_position_candidates.csv",
  "- regulatory_proximal_structure_context_candidates.csv",
  "- genome_plasticity_context_candidates.csv",
  "- exploratory_phage_prophage_adjacent_candidates.csv"
)

writeLines(report_lines, file.path(REPORT_DIR, "09_structure_context_prioritization_report.md"))

run_config <- data.table(
  parameter = c(
    "project_dir", "output_root", "output_dir",
    "min_stem_supported", "min_stem_strict",
    "min_arm_identity_supported", "min_arm_identity_strict",
    "max_mismatch", "gc_lower", "gc_upper",
    "top_n_candidates", "top_n_families",
    "duckdb_written"
  ),
  value = c(
    PROJECT_DIR, OUTPUT_ROOT, OUT_DIR,
    MIN_STEM_SUPPORTED, MIN_STEM_STRICT,
    MIN_ARM_SUPPORTED, MIN_ARM_STRICT,
    MAX_MISMATCH, GC_LOWER, GC_UPPER,
    TOP_N_CANDIDATES, TOP_N_FAMILIES,
    duckdb_written
  )
)

write_table(run_config, "09_run_config.csv")

message2("Script 09 complete.")
message2("Output directory: ", OUT_DIR)
message2("Candidates evaluated: ", n_total)
message2("Main interpretation-ready candidates: ", n_main)
message2("SC Tier 1 candidates: ", n_sc1)
message2("SC Tier 2 candidates: ", n_sc2)
message2("Report: ", file.path(REPORT_DIR, "09_structure_context_prioritization_report.md"))
