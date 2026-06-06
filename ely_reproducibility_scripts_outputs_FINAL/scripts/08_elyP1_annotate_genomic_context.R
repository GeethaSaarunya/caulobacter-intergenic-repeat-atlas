#!/usr/bin/env Rscript

###############################################################################
# 08_elyP1_annotate_genomic_context.R
#
# Paper 1_thesis / Ely Caulobacter project
#
# Purpose:
#   Add genomic-context annotation to prioritized hairpin-repeat candidates.
#
# This script reads candidate/family outputs from Scripts 06-07 and GenBank
# annotation tables from Script 02, then summarizes the local genomic context
# around each candidate and each repeat family.
#
# What this script is allowed to support:
#   - candidate genomic neighborhoods
#   - nearby annotation categories
#   - regulatory / recombination / mobile-element / phage-like context flags
#   - context-prioritized examples for manual review
#
# What this script does NOT prove:
#   - function
#   - causality
#   - experimentally validated structures
#   - phage-host mechanism
#
# Run locally:
#   source("08_elyP1_annotate_genomic_context.R")
#
# Output folder:
#   ~/Desktop/Ely/outputs_elyP1_paper1_thesis/08_genomic_context/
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
OUTPUT_DIR  <- file.path(OUTPUT_ROOT, "08_genomic_context")
TABLE_DIR   <- file.path(OUTPUT_DIR, "tables")
REPORT_DIR  <- file.path(OUTPUT_DIR, "reports")

for (d in c(OUTPUT_DIR, TABLE_DIR, REPORT_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

CONTEXT_WINDOW_BP <- as.integer(Sys.getenv("ELYP1_CONTEXT_WINDOW_BP", "5000"))
SENSITIVITY_WINDOWS_BP <- as.integer(strsplit(Sys.getenv("ELYP1_CONTEXT_SENSITIVITY_WINDOWS_BP", "500,1000,5000"), ",")[[1]])
TOP_N_CANDIDATES <- as.integer(Sys.getenv("ELYP1_CONTEXT_TOP_N_CANDIDATES", "100"))
TOP_N_FAMILIES <- as.integer(Sys.getenv("ELYP1_CONTEXT_TOP_N_FAMILIES", "50"))
PARALLEL_CORES <- as.integer(Sys.getenv("ELYP1_CORES", "6"))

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

first_existing_col <- function(dt, candidates) {
  hit <- intersect(candidates, names(dt))
  if (length(hit) == 0L) return(NA_character_)
  hit[1]
}

ensure_col <- function(dt, col, default = NA) {
  if (!col %in% names(dt)) dt[, (col) := default]
  invisible(dt)
}

ensure_cols <- function(dt, cols, default = NA) {
  for (cc in cols) ensure_col(dt, cc, default)
  invisible(dt)
}

min_or_na <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  if (length(x) == 0L || all(is.na(x))) return(NA_real_)
  min(x, na.rm = TRUE)
}

max_or_na <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  if (length(x) == 0L || all(is.na(x))) return(NA_real_)
  max(x, na.rm = TRUE)
}

collapse_unique <- function(x, n = 5L, sep = "; ") {
  x <- unique(na.omit(as.character(x)))
  x <- x[nzchar(x)]
  if (length(x) == 0L) return(NA_character_)
  if (length(x) > n) return(paste0(paste(x[seq_len(n)], collapse = sep), sep, "..."))
  paste(x, collapse = sep)
}

find_file <- function(filename) {
  direct <- c(
    file.path(OUTPUT_ROOT, filename),
    file.path(PROJECT_DIR, filename),
    file.path("/mnt/data", filename)
  )
  direct <- direct[file.exists(direct)]
  if (length(direct) > 0L) return(normalizePath(direct[1], winslash = "/", mustWork = TRUE))

  roots <- unique(c(OUTPUT_ROOT, PROJECT_DIR, "/mnt/data"))
  for (root in roots) {
    if (!dir.exists(root)) next
    hits <- list.files(root, pattern = paste0("^", gsub("\\.", "\\\\.", filename), "$"),
                       recursive = TRUE, full.names = TRUE)
    if (length(hits) > 0L) return(normalizePath(hits[1], winslash = "/", mustWork = TRUE))
  }
  NA_character_
}

read_required <- function(filename) {
  path <- find_file(filename)
  if (is.na(path) || !file.exists(path)) stop("Required file not found: ", filename)
  message2("Reading: ", path)
  fread(path)
}

read_optional <- function(filename) {
  path <- find_file(filename)
  if (is.na(path) || !file.exists(path)) {
    message2("Optional file not found: ", filename)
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

run_parallel <- function(X, FUN, cores = 1L) {
  cores <- max(1L, min(as.integer(cores), length(X)))
  if (length(X) == 0L) return(list())
  if (.Platform$OS.type != "windows" && cores > 1L) {
    return(parallel::mclapply(X, FUN, mc.cores = cores))
  }
  lapply(X, FUN)
}

safe_duckdb_write <- function(tables, db_path) {
  if (!requireNamespace("duckdb", quietly = TRUE) || !requireNamespace("DBI", quietly = TRUE)) {
    return(FALSE)
  }
  con <- DBI::dbConnect(duckdb::duckdb(), dbdir = db_path, read_only = FALSE)
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)
  for (nm in names(tables)) {
    dt <- tables[[nm]]
    if (is.null(dt)) dt <- data.table(.placeholder = character())
    if (!is.data.table(dt)) dt <- as.data.table(dt)
    if (ncol(dt) == 0L) dt <- data.table(.placeholder = character())
    DBI::dbWriteTable(con, nm, as.data.frame(dt), overwrite = TRUE)
  }
  TRUE
}

###############################################################################
# 2. Read inputs
###############################################################################

ranked_candidates <- read_required("ranked_hairpin_repeat_candidates_all.csv")
ranked_families   <- read_optional("ranked_hairpin_repeat_families.csv")
features          <- read_required("genome_features_compact.csv")
intergenic        <- read_optional("intergenic_regions_all.csv")
cross_candidate   <- read_optional("candidate_cross_genome_conservation_summary.csv")
cross_family      <- read_optional("family_cross_genome_conservation_summary.csv")
msa_whole         <- read_optional("msa_alignment_metrics_by_family.csv")
msa_hairpin       <- read_optional("hairpin_window_msa_alignment_metrics_by_family.csv")

# Harmonize family IDs.
for (obj_name in c("ranked_candidates", "ranked_families", "cross_candidate", "cross_family", "msa_whole", "msa_hairpin")) {
  dt <- get(obj_name)
  if (nrow(dt) > 0L && !"repeat_family_id" %in% names(dt) && "primary_repeat_family_id" %in% names(dt)) {
    setnames(dt, "primary_repeat_family_id", "repeat_family_id")
  }
  assign(obj_name, dt)
}

###############################################################################
# 3. Prepare candidate table
###############################################################################

cand <- copy(ranked_candidates)
if (!"repeat_family_id" %in% names(cand) && "primary_repeat_family_id" %in% names(cand)) {
  setnames(cand, "primary_repeat_family_id", "repeat_family_id")
}

required_candidate_cols <- c(
  "repeat_candidate_id", "repeat_family_id", "genome_id", "intergenic_id",
  "intergenic_start", "intergenic_end", "intergenic_length_bp",
  "upstream_locus_tag", "upstream_gene", "upstream_product", "upstream_strand",
  "downstream_locus_tag", "downstream_gene", "downstream_product", "downstream_strand",
  "orientation_class", "candidate_priority_tier", "candidate_priority_score",
  "any_stringent_hairpin", "any_permissive_hairpin", "best_stem_bp",
  "best_loop_bp", "best_arm_identity", "best_mismatches",
  "n_cross_genome_partner_genomes", "best_bitscore", "best_pident"
)
ensure_cols(cand, required_candidate_cols, NA)

cand[, intergenic_start := safe_int(intergenic_start, NA_integer_)]
cand[, intergenic_end := safe_int(intergenic_end, NA_integer_)]
cand[, intergenic_length_bp := safe_int(intergenic_length_bp, NA_integer_)]
cand[, candidate_priority_score := safe_num(candidate_priority_score, 0)]
cand[, any_stringent_hairpin := safe_logical(any_stringent_hairpin)]
cand[, any_permissive_hairpin := safe_logical(any_permissive_hairpin)]
cand[, candidate_context_id := paste(genome_id, repeat_candidate_id, intergenic_id, sep = "__")]

# Keep only rows with coordinates.
cand <- cand[!is.na(genome_id) & !is.na(intergenic_start) & !is.na(intergenic_end)]

###############################################################################
# 4. Prepare feature context table
###############################################################################

feat <- copy(features)
ensure_cols(feat, c(
  "genome_id", "feature_id", "feature_type", "feature_start_min", "feature_end_max",
  "strand", "locus_tag", "gene", "product", "note", "mobile_element_type",
  "regulatory_class", "context_class", "phage_like", "mobile_element", "recombination",
  "regulatory", "defense_or_stress", "hypothetical", "candidate_context_feature_for_exploratory_step"
), NA)

feat[, feature_start_min := safe_int(feature_start_min, NA_integer_)]
feat[, feature_end_max := safe_int(feature_end_max, NA_integer_)]
feat <- feat[!is.na(genome_id) & !is.na(feature_start_min) & !is.na(feature_end_max)]
feat <- feat[feature_type != "source"]

feat[, context_text := tolower(paste(
  feature_type, locus_tag, gene, product, note, mobile_element_type, regulatory_class, context_class,
  sep = " | "
))]

# Combine Script 02 flags with text-derived categories. These are annotation categories,
# not functional validation.
feat[, cat_phage_or_prophage := safe_logical(phage_like) |
       grepl("phage|prophage|viral|capsid|tail fiber|terminase|portal|baseplate", context_text)]
feat[, cat_mobile_element := safe_logical(mobile_element) |
       grepl("mobile|transposase|transposon|insertion sequence|integrative|conjugative|plasmid", context_text)]
feat[, cat_recombination_or_integrase := safe_logical(recombination) |
       grepl("recombin|integrase|resolvase|invertase|excisionase|xer|rec[a-z]", context_text)]
feat[, cat_regulatory_or_transcription := safe_logical(regulatory) |
       grepl("regulator|transcription|sigma|response regulator|two-component|histidine kinase|sensor kinase|dna-binding|helix-turn-helix|repressor|activator|riboswitch|promoter|terminator", context_text)]
feat[, cat_defense_or_stress := safe_logical(defense_or_stress) |
       grepl("stress|toxin|antitoxin|restriction|modification|crispr|cas[0-9]|defense|resistance|oxidative|heat shock|cold shock|dna repair", context_text)]
feat[, cat_transport_or_membrane := grepl("transport|transporter|permease|efflux|membrane|porin|channel|abc|tonb|receptor", context_text)]
feat[, cat_signaling_or_motility := grepl("flagell|pilus|pili|chemotaxis|methyl-accepting|motility|cyclic|diguanylate|ggdef|eal", context_text)]
feat[, cat_metabolism_or_enzyme := grepl("dehydrogenase|synthetase|synthase|kinase|phosphatase|transferase|hydrolase|oxidase|reductase|ligase|isomerase|enzyme|metabolism", context_text)]
feat[, cat_hypothetical := safe_logical(hypothetical) | grepl("hypothetical|uncharacterized|conserved protein", context_text)]
feat[, cat_rna_feature := feature_type %in% c("tRNA", "rRNA", "ncRNA", "tmRNA", "misc_RNA")]
feat[, cat_repeat_region_annotation := feature_type %in% c("repeat_region") | grepl("repeat", context_text)]

category_cols <- c(
  "cat_phage_or_prophage", "cat_mobile_element", "cat_recombination_or_integrase",
  "cat_regulatory_or_transcription", "cat_defense_or_stress", "cat_transport_or_membrane",
  "cat_signaling_or_motility", "cat_metabolism_or_enzyme", "cat_hypothetical",
  "cat_rna_feature", "cat_repeat_region_annotation"
)

feat[, any_context_category := Reduce(`|`, lapply(.SD, safe_logical)), .SDcols = category_cols]

# Keep all nearby features, but these categories will define the summaries.
feat_context <- feat[, .(
  genome_id, feature_id, feature_type, feature_start_min, feature_end_max, strand,
  locus_tag, gene, product, note, context_class,
  cat_phage_or_prophage, cat_mobile_element, cat_recombination_or_integrase,
  cat_regulatory_or_transcription, cat_defense_or_stress, cat_transport_or_membrane,
  cat_signaling_or_motility, cat_metabolism_or_enzyme, cat_hypothetical,
  cat_rna_feature, cat_repeat_region_annotation, any_context_category
)]

###############################################################################
# 5. Collect nearby features
###############################################################################

collect_nearby_for_genome <- function(gid) {
  csub <- cand[genome_id == gid]
  fsub <- feat_context[genome_id == gid]
  if (nrow(csub) == 0L || nrow(fsub) == 0L) return(data.table())

  out <- vector("list", nrow(csub))
  for (i in seq_len(nrow(csub))) {
    row <- csub[i]
    start <- as.integer(row$intergenic_start)
    end <- as.integer(row$intergenic_end)
    if (is.na(start) || is.na(end)) next

    lo <- min(start, end) - CONTEXT_WINDOW_BP
    hi <- max(start, end) + CONTEXT_WINDOW_BP

    nearby <- fsub[feature_end_max >= lo & feature_start_min <= hi]
    if (nrow(nearby) == 0L) next

    nearby[, distance_to_candidate_bp := fifelse(feature_end_max < start,
                                                 start - feature_end_max,
                                                 fifelse(feature_start_min > end,
                                                         feature_start_min - end,
                                                         0L))]
    nearby <- nearby[distance_to_candidate_bp <= CONTEXT_WINDOW_BP]
    if (nrow(nearby) == 0L) next

    nearby[, candidate_context_id := row$candidate_context_id]
    nearby[, repeat_candidate_id := row$repeat_candidate_id]
    nearby[, repeat_family_id := row$repeat_family_id]
    nearby[, intergenic_id := row$intergenic_id]
    nearby[, intergenic_start := start]
    nearby[, intergenic_end := end]
    nearby[, candidate_priority_tier := row$candidate_priority_tier]
    nearby[, candidate_priority_score := safe_num(row$candidate_priority_score, 0)]
    nearby[, relative_position := fifelse(feature_end_max < start, "upstream_window",
                                          fifelse(feature_start_min > end, "downstream_window", "overlap_or_flank"))]
    out[[i]] <- nearby
  }
  rbindlist(out, fill = TRUE)
}

message2("Collecting nearby annotation context within ±", CONTEXT_WINDOW_BP, " bp...")
genome_ids <- sort(unique(cand$genome_id))
nearby_list <- run_parallel(genome_ids, collect_nearby_for_genome, PARALLEL_CORES)
nearby_features <- rbindlist(nearby_list, use.names = TRUE, fill = TRUE)

if (nrow(nearby_features) == 0L) {
  nearby_features <- data.table(
    candidate_context_id = character(), repeat_candidate_id = character(), repeat_family_id = character(),
    genome_id = character(), intergenic_id = character(), feature_id = character(), feature_type = character(),
    distance_to_candidate_bp = integer()
  )
}

###############################################################################
# 6. Candidate-level context summary
###############################################################################

summarize_nearby <- function(dt) {
  if (nrow(dt) == 0L) {
    return(data.table(candidate_context_id = character()))
  }
  dt[, .(
    n_nearby_features = as.integer(.N),
    n_flagged_context_features = as.integer(sum(any_context_category %in% TRUE, na.rm = TRUE)),
    nearest_feature_distance_bp = as.numeric(min_or_na(distance_to_candidate_bp)),

    n_phage_or_prophage = as.integer(sum(cat_phage_or_prophage %in% TRUE, na.rm = TRUE)),
    nearest_phage_or_prophage_bp = as.numeric(min_or_na(distance_to_candidate_bp[cat_phage_or_prophage %in% TRUE])),

    n_mobile_element = as.integer(sum(cat_mobile_element %in% TRUE, na.rm = TRUE)),
    nearest_mobile_element_bp = as.numeric(min_or_na(distance_to_candidate_bp[cat_mobile_element %in% TRUE])),

    n_recombination_or_integrase = as.integer(sum(cat_recombination_or_integrase %in% TRUE, na.rm = TRUE)),
    nearest_recombination_or_integrase_bp = as.numeric(min_or_na(distance_to_candidate_bp[cat_recombination_or_integrase %in% TRUE])),

    n_regulatory_or_transcription = as.integer(sum(cat_regulatory_or_transcription %in% TRUE, na.rm = TRUE)),
    nearest_regulatory_or_transcription_bp = as.numeric(min_or_na(distance_to_candidate_bp[cat_regulatory_or_transcription %in% TRUE])),

    n_defense_or_stress = as.integer(sum(cat_defense_or_stress %in% TRUE, na.rm = TRUE)),
    nearest_defense_or_stress_bp = as.numeric(min_or_na(distance_to_candidate_bp[cat_defense_or_stress %in% TRUE])),

    n_transport_or_membrane = as.integer(sum(cat_transport_or_membrane %in% TRUE, na.rm = TRUE)),
    n_signaling_or_motility = as.integer(sum(cat_signaling_or_motility %in% TRUE, na.rm = TRUE)),
    n_metabolism_or_enzyme = as.integer(sum(cat_metabolism_or_enzyme %in% TRUE, na.rm = TRUE)),
    n_hypothetical = as.integer(sum(cat_hypothetical %in% TRUE, na.rm = TRUE)),
    n_rna_feature = as.integer(sum(cat_rna_feature %in% TRUE, na.rm = TRUE)),
    n_repeat_region_annotation = as.integer(sum(cat_repeat_region_annotation %in% TRUE, na.rm = TRUE)),

    nearest_context_products = collapse_unique(product[any_context_category %in% TRUE], n = 6L),
    nearest_context_locus_tags = collapse_unique(locus_tag[any_context_category %in% TRUE], n = 6L)
  ), by = candidate_context_id]
}

candidate_context_summary <- summarize_nearby(nearby_features)

candidate_base <- cand[, .(
  candidate_context_id, repeat_candidate_id, repeat_family_id, genome_id, intergenic_id,
  intergenic_start, intergenic_end, intergenic_length_bp,
  upstream_locus_tag, upstream_gene, upstream_product, upstream_strand,
  downstream_locus_tag, downstream_gene, downstream_product, downstream_strand,
  orientation_class, candidate_priority_tier, candidate_priority_score,
  any_stringent_hairpin, any_permissive_hairpin, best_stem_bp, best_loop_bp,
  best_arm_identity, best_mismatches, n_cross_genome_partner_genomes, best_bitscore, best_pident
)]

candidate_context <- merge(candidate_base, candidate_context_summary, by = "candidate_context_id", all.x = TRUE)

count_cols <- grep("^n_", names(candidate_context), value = TRUE)
for (cc in count_cols) candidate_context[is.na(get(cc)), (cc) := 0L]

candidate_context[, any_phage_or_prophage_context := n_phage_or_prophage > 0]
candidate_context[, any_mobile_element_context := n_mobile_element > 0]
candidate_context[, any_recombination_or_integrase_context := n_recombination_or_integrase > 0]
candidate_context[, any_regulatory_or_transcription_context := n_regulatory_or_transcription > 0]
candidate_context[, any_defense_or_stress_context := n_defense_or_stress > 0]
candidate_context[, any_transport_or_membrane_context := n_transport_or_membrane > 0]
candidate_context[, any_signaling_or_motility_context := n_signaling_or_motility > 0]
candidate_context[, any_hypothetical_context := n_hypothetical > 0]

candidate_context[, n_major_context_categories := rowSums(.SD, na.rm = TRUE), .SDcols = c(
  "any_phage_or_prophage_context", "any_mobile_element_context", "any_recombination_or_integrase_context",
  "any_regulatory_or_transcription_context", "any_defense_or_stress_context",
  "any_transport_or_membrane_context", "any_signaling_or_motility_context", "any_hypothetical_context"
)]

make_context_label <- function(phage, mobile, recomb, reg, defense, transport, signaling, hypothetical) {
  labs <- c(
    if (phage) "phage/prophage-like" else NA_character_,
    if (mobile) "mobile-element" else NA_character_,
    if (recomb) "recombination/integrase" else NA_character_,
    if (reg) "regulatory/transcription" else NA_character_,
    if (defense) "defense/stress" else NA_character_,
    if (transport) "transport/membrane" else NA_character_,
    if (signaling) "signaling/motility" else NA_character_,
    if (hypothetical) "hypothetical-neighborhood" else NA_character_
  )
  labs <- labs[!is.na(labs)]
  if (length(labs) == 0L) return("no flagged context within window")
  paste(labs, collapse = "; ")
}

candidate_context[, context_category_label := mapply(
  make_context_label,
  any_phage_or_prophage_context,
  any_mobile_element_context,
  any_recombination_or_integrase_context,
  any_regulatory_or_transcription_context,
  any_defense_or_stress_context,
  any_transport_or_membrane_context,
  any_signaling_or_motility_context,
  any_hypothetical_context,
  SIMPLIFY = TRUE
)]

candidate_context[, flanking_context_text := paste(
  "upstream:", ifelse(is.na(upstream_product), "NA", upstream_product),
  "| downstream:", ifelse(is.na(downstream_product), "NA", downstream_product)
)]

candidate_context[, context_priority_score := safe_num(candidate_priority_score, 0) +
                    8 * as.integer(any_regulatory_or_transcription_context) +
                    8 * as.integer(any_recombination_or_integrase_context) +
                    6 * as.integer(any_mobile_element_context) +
                    5 * as.integer(any_defense_or_stress_context) +
                    4 * as.integer(any_phage_or_prophage_context) +
                    3 * as.integer(any_signaling_or_motility_context) +
                    2 * as.integer(any_transport_or_membrane_context) +
                    pmin(n_major_context_categories, 5)]

setorder(candidate_context, -context_priority_score, -candidate_priority_score)

###############################################################################
# 7. Family-level context summary
###############################################################################

family_context <- candidate_context[, .(
  n_candidates = as.integer(.N),
  n_genomes = as.integer(uniqueN(genome_id)),
  genomes_present = collapse_unique(genome_id, n = 10L),
  best_context_priority_score = as.numeric(max_or_na(context_priority_score)),
  median_context_priority_score = as.numeric(median(safe_num(context_priority_score, 0), na.rm = TRUE)),
  n_candidates_with_any_flagged_context = as.integer(sum(n_major_context_categories > 0, na.rm = TRUE)),
  pct_candidates_with_any_flagged_context = as.numeric(mean(n_major_context_categories > 0, na.rm = TRUE)),

  n_phage_or_prophage_context = as.integer(sum(any_phage_or_prophage_context, na.rm = TRUE)),
  n_mobile_element_context = as.integer(sum(any_mobile_element_context, na.rm = TRUE)),
  n_recombination_or_integrase_context = as.integer(sum(any_recombination_or_integrase_context, na.rm = TRUE)),
  n_regulatory_or_transcription_context = as.integer(sum(any_regulatory_or_transcription_context, na.rm = TRUE)),
  n_defense_or_stress_context = as.integer(sum(any_defense_or_stress_context, na.rm = TRUE)),
  n_transport_or_membrane_context = as.integer(sum(any_transport_or_membrane_context, na.rm = TRUE)),
  n_signaling_or_motility_context = as.integer(sum(any_signaling_or_motility_context, na.rm = TRUE)),
  n_hypothetical_context = as.integer(sum(any_hypothetical_context, na.rm = TRUE)),

  top_context_category_labels = collapse_unique(context_category_label[n_major_context_categories > 0], n = 6L),
  top_flanking_contexts = collapse_unique(flanking_context_text, n = 4L),
  top_repeat_candidate_id = repeat_candidate_id[which.max(context_priority_score)],
  top_genome_id = genome_id[which.max(context_priority_score)],
  top_intergenic_id = intergenic_id[which.max(context_priority_score)]
), by = repeat_family_id]

if (nrow(ranked_families) > 0L) {
  keep <- intersect(names(ranked_families), c(
    "repeat_family_id", "family_priority_score", "family_priority_tier", "family_rank_overall",
    "n_primary_repeat_candidates", "n_stringent_candidates", "n_high_confidence_candidates",
    "best_candidate_priority_score", "best_hairpin_score", "max_stem_bp", "median_arm_identity"
  ))
  family_context <- merge(family_context, unique(ranked_families[, ..keep]), by = "repeat_family_id", all.x = TRUE)
}

if (nrow(cross_family) > 0L) {
  keep <- intersect(names(cross_family), c(
    "repeat_family_id", "has_direct_cross_genome_support", "has_strong_cross_genome_support",
    "total_genomes_with_direct_support", "n_cross_genome_partner_genomes",
    "family_max_cross_genome_partner_genomes", "conservation_support_class",
    "conservation_alignment_score"
  ))
  family_context <- merge(family_context, unique(cross_family[, ..keep]), by = "repeat_family_id", all.x = TRUE)
}

setorder(family_context, -best_context_priority_score, -n_candidates_with_any_flagged_context)

###############################################################################
# 8. Context summaries and sensitivity windows
###############################################################################

context_by_genome <- candidate_context[, .(
  n_candidates = as.integer(.N),
  n_with_any_flagged_context = as.integer(sum(n_major_context_categories > 0, na.rm = TRUE)),
  pct_with_any_flagged_context = as.numeric(mean(n_major_context_categories > 0, na.rm = TRUE)),
  n_phage_or_prophage_context = as.integer(sum(any_phage_or_prophage_context, na.rm = TRUE)),
  n_mobile_element_context = as.integer(sum(any_mobile_element_context, na.rm = TRUE)),
  n_recombination_or_integrase_context = as.integer(sum(any_recombination_or_integrase_context, na.rm = TRUE)),
  n_regulatory_or_transcription_context = as.integer(sum(any_regulatory_or_transcription_context, na.rm = TRUE)),
  n_defense_or_stress_context = as.integer(sum(any_defense_or_stress_context, na.rm = TRUE)),
  n_transport_or_membrane_context = as.integer(sum(any_transport_or_membrane_context, na.rm = TRUE)),
  n_signaling_or_motility_context = as.integer(sum(any_signaling_or_motility_context, na.rm = TRUE))
), by = genome_id]

context_by_candidate_tier <- candidate_context[, .(
  n_candidates = as.integer(.N),
  n_with_any_flagged_context = as.integer(sum(n_major_context_categories > 0, na.rm = TRUE)),
  pct_with_any_flagged_context = as.numeric(mean(n_major_context_categories > 0, na.rm = TRUE)),
  median_context_priority_score = as.numeric(median(safe_num(context_priority_score, 0), na.rm = TRUE)),
  n_regulatory_or_transcription_context = as.integer(sum(any_regulatory_or_transcription_context, na.rm = TRUE)),
  n_recombination_or_integrase_context = as.integer(sum(any_recombination_or_integrase_context, na.rm = TRUE)),
  n_mobile_element_context = as.integer(sum(any_mobile_element_context, na.rm = TRUE)),
  n_phage_or_prophage_context = as.integer(sum(any_phage_or_prophage_context, na.rm = TRUE))
), by = candidate_priority_tier]

category_summary <- data.table(
  category = c(
    "phage_or_prophage", "mobile_element", "recombination_or_integrase",
    "regulatory_or_transcription", "defense_or_stress", "transport_or_membrane",
    "signaling_or_motility", "hypothetical"
  ),
  n_candidates = c(
    sum(candidate_context$any_phage_or_prophage_context, na.rm = TRUE),
    sum(candidate_context$any_mobile_element_context, na.rm = TRUE),
    sum(candidate_context$any_recombination_or_integrase_context, na.rm = TRUE),
    sum(candidate_context$any_regulatory_or_transcription_context, na.rm = TRUE),
    sum(candidate_context$any_defense_or_stress_context, na.rm = TRUE),
    sum(candidate_context$any_transport_or_membrane_context, na.rm = TRUE),
    sum(candidate_context$any_signaling_or_motility_context, na.rm = TRUE),
    sum(candidate_context$any_hypothetical_context, na.rm = TRUE)
  )
)
category_summary[, pct_candidates := n_candidates / max(1L, nrow(candidate_context))]

# Sensitivity: how context calls change under different windows.
context_sensitivity_candidate <- rbindlist(lapply(SENSITIVITY_WINDOWS_BP, function(w) {
  nf <- nearby_features[distance_to_candidate_bp <= w]
  if (nrow(nf) == 0L) {
    base <- unique(candidate_context[, .(candidate_context_id, repeat_candidate_id, repeat_family_id, genome_id)])
    base[, `:=`(window_bp = w, any_flagged_context = FALSE, any_regulatory_or_transcription = FALSE,
                any_recombination_or_integrase = FALSE, any_mobile_element = FALSE,
                any_phage_or_prophage = FALSE, n_flagged_context_features = 0L)]
    return(base)
  }
  s <- nf[, .(
    n_flagged_context_features = as.integer(sum(any_context_category %in% TRUE, na.rm = TRUE)),
    any_flagged_context = any(any_context_category %in% TRUE, na.rm = TRUE),
    any_regulatory_or_transcription = any(cat_regulatory_or_transcription %in% TRUE, na.rm = TRUE),
    any_recombination_or_integrase = any(cat_recombination_or_integrase %in% TRUE, na.rm = TRUE),
    any_mobile_element = any(cat_mobile_element %in% TRUE, na.rm = TRUE),
    any_phage_or_prophage = any(cat_phage_or_prophage %in% TRUE, na.rm = TRUE)
  ), by = .(candidate_context_id, repeat_candidate_id, repeat_family_id, genome_id)]
  base <- unique(candidate_context[, .(candidate_context_id, repeat_candidate_id, repeat_family_id, genome_id)])
  s <- merge(base, s, by = c("candidate_context_id", "repeat_candidate_id", "repeat_family_id", "genome_id"), all.x = TRUE)
  for (cc in c("any_flagged_context", "any_regulatory_or_transcription", "any_recombination_or_integrase", "any_mobile_element", "any_phage_or_prophage")) {
    s[is.na(get(cc)), (cc) := FALSE]
  }
  s[is.na(n_flagged_context_features), n_flagged_context_features := 0L]
  s[, window_bp := w]
  s
}), fill = TRUE)

context_sensitivity_summary <- context_sensitivity_candidate[, .(
  n_candidates = as.integer(.N),
  n_any_flagged_context = as.integer(sum(any_flagged_context, na.rm = TRUE)),
  pct_any_flagged_context = as.numeric(mean(any_flagged_context, na.rm = TRUE)),
  n_regulatory_or_transcription = as.integer(sum(any_regulatory_or_transcription, na.rm = TRUE)),
  n_recombination_or_integrase = as.integer(sum(any_recombination_or_integrase, na.rm = TRUE)),
  n_mobile_element = as.integer(sum(any_mobile_element, na.rm = TRUE)),
  n_phage_or_prophage = as.integer(sum(any_phage_or_prophage, na.rm = TRUE))
), by = window_bp]

context_sensitivity_family <- context_sensitivity_candidate[, .(
  any_flagged_context = any(any_flagged_context, na.rm = TRUE),
  any_regulatory_or_transcription = any(any_regulatory_or_transcription, na.rm = TRUE),
  any_recombination_or_integrase = any(any_recombination_or_integrase, na.rm = TRUE),
  any_mobile_element = any(any_mobile_element, na.rm = TRUE),
  any_phage_or_prophage = any(any_phage_or_prophage, na.rm = TRUE)
), by = .(window_bp, repeat_family_id)]

context_sensitivity_family_summary <- context_sensitivity_family[, .(
  n_families = as.integer(.N),
  n_any_flagged_context = as.integer(sum(any_flagged_context, na.rm = TRUE)),
  pct_any_flagged_context = as.numeric(mean(any_flagged_context, na.rm = TRUE)),
  n_regulatory_or_transcription = as.integer(sum(any_regulatory_or_transcription, na.rm = TRUE)),
  n_recombination_or_integrase = as.integer(sum(any_recombination_or_integrase, na.rm = TRUE)),
  n_mobile_element = as.integer(sum(any_mobile_element, na.rm = TRUE)),
  n_phage_or_prophage = as.integer(sum(any_phage_or_prophage, na.rm = TRUE))
), by = window_bp]

###############################################################################
# 9. Manual-review tables
###############################################################################

top_context_candidates <- candidate_context[seq_len(min(.N, TOP_N_CANDIDATES))]
top_context_families <- family_context[seq_len(min(.N, TOP_N_FAMILIES))]

# A compact flanking-neighborhood table for manuscript/example review.
flanking_neighborhoods <- candidate_context[, .(
  repeat_candidate_id, repeat_family_id, genome_id, intergenic_id,
  candidate_priority_tier, candidate_priority_score, context_priority_score,
  orientation_class,
  upstream_locus_tag, upstream_gene, upstream_product, upstream_strand,
  downstream_locus_tag, downstream_gene, downstream_product, downstream_strand,
  context_category_label, nearest_context_products
)]
setorder(flanking_neighborhoods, -context_priority_score, -candidate_priority_score)

###############################################################################
# 10. Write outputs
###############################################################################

write_table(nearby_features, "candidate_nearby_context_features_long.csv")
write_table(candidate_context, "candidate_genomic_context_summary.csv")
write_table(family_context, "family_genomic_context_summary.csv")
write_table(context_by_genome, "context_by_genome.csv")
write_table(context_by_candidate_tier, "context_by_candidate_tier.csv")
write_table(category_summary, "context_category_summary.csv")
write_table(context_sensitivity_candidate, "context_window_sensitivity_candidate_long.csv")
write_table(context_sensitivity_summary, "context_window_sensitivity_candidate_summary.csv")
write_table(context_sensitivity_family, "context_window_sensitivity_family_long.csv")
write_table(context_sensitivity_family_summary, "context_window_sensitivity_family_summary.csv")
write_table(top_context_candidates, "top_context_candidates_for_manual_review.csv")
write_table(top_context_families, "top_context_families_for_manual_review.csv")
write_table(flanking_neighborhoods, "flanking_gene_neighborhoods_for_review.csv")

run_config <- data.table(
  parameter = c("CONTEXT_WINDOW_BP", "SENSITIVITY_WINDOWS_BP", "TOP_N_CANDIDATES", "TOP_N_FAMILIES", "PARALLEL_CORES"),
  value = c(CONTEXT_WINDOW_BP, paste(SENSITIVITY_WINDOWS_BP, collapse = ","), TOP_N_CANDIDATES, TOP_N_FAMILIES, PARALLEL_CORES)
)
write_table(run_config, "08_context_run_config.csv")

# Optional DuckDB bundle.
duckdb_written <- safe_duckdb_write(list(
  candidate_nearby_context_features_long = nearby_features,
  candidate_genomic_context_summary = candidate_context,
  family_genomic_context_summary = family_context,
  context_by_genome = context_by_genome,
  context_by_candidate_tier = context_by_candidate_tier,
  context_category_summary = category_summary,
  context_window_sensitivity_candidate_summary = context_sensitivity_summary,
  context_window_sensitivity_family_summary = context_sensitivity_family_summary,
  top_context_candidates_for_manual_review = top_context_candidates,
  top_context_families_for_manual_review = top_context_families,
  flanking_gene_neighborhoods_for_review = flanking_neighborhoods
), file.path(OUTPUT_DIR, "genomic_context_tables.duckdb"))

###############################################################################
# 11. Report
###############################################################################

report_lines <- c(
  "# Script 08 genomic-context annotation report",
  "",
  paste0("Output directory: ", OUTPUT_DIR),
  paste0("Context window: ±", CONTEXT_WINDOW_BP, " bp"),
  paste0("Sensitivity windows: ", paste(SENSITIVITY_WINDOWS_BP, collapse = ", "), " bp"),
  paste0("Candidates annotated: ", nrow(candidate_context)),
  paste0("Families annotated: ", nrow(family_context)),
  paste0("Nearby feature rows: ", nrow(nearby_features)),
  paste0("DuckDB written: ", duckdb_written),
  "",
  "## High-level context counts",
  paste0("Candidates with any flagged context: ", sum(candidate_context$n_major_context_categories > 0, na.rm = TRUE), " / ", nrow(candidate_context)),
  paste0("Candidates near regulatory/transcription annotations: ", sum(candidate_context$any_regulatory_or_transcription_context, na.rm = TRUE)),
  paste0("Candidates near recombination/integrase annotations: ", sum(candidate_context$any_recombination_or_integrase_context, na.rm = TRUE)),
  paste0("Candidates near mobile-element annotations: ", sum(candidate_context$any_mobile_element_context, na.rm = TRUE)),
  paste0("Candidates near phage/prophage-like annotations: ", sum(candidate_context$any_phage_or_prophage_context, na.rm = TRUE)),
  "",
  "## Interpretation notes",
  "- This script summarizes annotation context only.",
  "- Nearby annotation does not establish function or mechanism.",
  "- Phage/prophage-like context is exploratory and should not be treated as direct phage-host evidence.",
  "- Use these outputs to select discussion examples and to prepare Script 08B figures."
)

writeLines(report_lines, con = file.path(REPORT_DIR, "08_genomic_context_report.md"))

message2("Script 08 complete.")
message2("Output directory: ", OUTPUT_DIR)
message2("Candidates annotated: ", nrow(candidate_context))
message2("Families annotated: ", nrow(family_context))
message2("Nearby feature rows: ", nrow(nearby_features))
message2("Report: ", file.path(REPORT_DIR, "08_genomic_context_report.md"))

###############################################################################
# End of Script 08
###############################################################################
