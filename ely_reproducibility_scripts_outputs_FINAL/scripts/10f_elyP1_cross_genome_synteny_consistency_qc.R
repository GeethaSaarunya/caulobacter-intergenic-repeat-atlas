# ============================================================================== 
# Ely Paper 1 / Caulobacter repeat atlas
# Script 10F REDO6: cross-genome flanking-context / synteny-proxy QC
# ------------------------------------------------------------------------------
# What this script does
#   Adds conservative flanking-context consistency summaries to Script07 cross-
#   genome candidate links using Script03 intergenic flanking-gene annotations.
#
# Why REDO6 exists
#   Earlier 10F versions were brittle because the link table can contain several
#   possible ID systems: qseqid/sseqid BLAST-style IDs, q_intergenic_id/
#   s_intergenic_id intergenic IDs, primary/partner intergenic IDs, and primary/
#   partner BLAST IDs. REDO6 tests all available query/subject key pairs and
#   automatically chooses the pair with the best context-map recovery.
#
# Claim boundary
#   This is flanking-context / synteny-proxy QC only. It is NOT functional
#   validation, not orthology proof, not RNA validation, and not mechanism.
# ============================================================================== 

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) stop("Install data.table")
})
library(data.table)

SCRIPT_NAME <- "10f_elyP1_cross_genome_synteny_consistency_qc_REDO7.R"
RUN_STARTED <- Sys.time()
PROJECT_DIR <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
OUTPUT_ROOT <- file.path(PROJECT_DIR, "outputs_elyP1_paper1_thesis")
OUT_DIR <- file.path(OUTPUT_ROOT, "10f_cross_genome_synteny_consistency_qc")
TABLE_DIR <- file.path(OUT_DIR, "tables")
REPORT_DIR <- file.path(OUT_DIR, "reports")
for (d in c(OUT_DIR, TABLE_DIR, REPORT_DIR)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

find_file <- function(filename, roots = c(OUTPUT_ROOT, PROJECT_DIR, "/mnt/data")) {
  direct <- file.path(roots, filename)
  hits <- direct[file.exists(direct)]
  if (!length(hits)) {
    hits <- unique(unlist(lapply(roots[file.exists(roots)], function(r) {
      list.files(r, pattern = paste0("^", basename(filename), "$"), recursive = TRUE, full.names = TRUE)
    }), use.names = FALSE))
    hits <- hits[file.exists(hits)]
  }
  if (!length(hits)) return(NA_character_)
  normalizePath(hits[[1]], winslash = "/", mustWork = TRUE)
}

write_table <- function(dt, filename) {
  fwrite(as.data.table(dt), file.path(TABLE_DIR, filename))
}

pct <- function(n, d) {
  # Vector-safe percent helper. Avoid base::ifelse() with a scalar test
  # and vector numerator because it returns length 1 and data.table may recycle
  # the first percentage across all rows.
  n <- as.numeric(n)
  d <- as.numeric(d)
  if (length(d) == 1L) {
    if (is.na(d) || d <= 0) return(rep(NA_real_, length(n)))
    return(100 * n / d)
  }
  if (length(n) == 1L && length(d) > 1L) n <- rep(n, length(d))
  out <- rep(NA_real_, max(length(n), length(d)))
  ok <- !is.na(d) & d > 0
  out[ok] <- 100 * n[ok] / d[ok]
  out
}

first_existing <- function(candidates, names_vec) {
  hit <- intersect(candidates, names_vec)
  if (length(hit)) hit[[1]] else NA_character_
}

normalize_intergenic_id <- function(x) {
  x <- as.character(x)
  x[x %in% c("", "NA", "NaN", "NULL", "null", "None", "none")] <- NA_character_
  # Convert BLAST-style IDs such as CB13b1a_CB13b1a_IG00024 to
  # intergenic IDs such as CB13b1a__IG00024.
  x <- sub("^([^_]+)_\\1_(IG[0-9]+)$", "\\1__\\2", x)
  x <- sub("^([^_]+)_([^_]+)_(IG[0-9]+)$", "\\1__\\3", x)
  x
}

norm_text <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x[x %in% c("", "NA", "NaN", "NULL", "null", "None", "none")] <- NA_character_
  x
}

norm_words <- function(x) {
  x <- tolower(gsub("[^a-zA-Z0-9]+", " ", norm_text(x)))
  x <- trimws(x)
  x[x %in% c("", "na", "nan", "none", "null")] <- NA_character_
  x
}

exact_concord_raw <- function(a, b) {
  aa <- norm_text(a); bb <- norm_text(b)
  !is.na(aa) & !is.na(bb) & aa == bb
}

exact_concord_words <- function(a, b) {
  aa <- norm_words(a); bb <- norm_words(b)
  !is.na(aa) & !is.na(bb) & aa == bb
}

partial_token_concord <- function(a, b) {
  aa <- norm_words(a); bb <- norm_words(b)
  out <- rep(FALSE, length(aa))
  if (!length(out)) return(out)
  drop <- c("protein", "putative", "hypothetical", "family", "domain", "subunit",
            "like", "probable", "predicted", "conserved", "uncharacterized")
  for (i in seq_along(aa)) {
    if (is.na(aa[i]) || is.na(bb[i])) next
    ta <- unique(strsplit(aa[i], "\\s+")[[1]])
    tb <- unique(strsplit(bb[i], "\\s+")[[1]])
    ta <- ta[nchar(ta) >= 4 & !(ta %in% drop)]
    tb <- tb[nchar(tb) >= 4 & !(tb %in% drop)]
    out[i] <- length(intersect(ta, tb)) > 0
  }
  out
}

collapse_mode <- function(x) {
  x <- norm_text(x)
  x <- x[!is.na(x)]
  if (!length(x)) return(NA_character_)
  names(sort(table(x), decreasing = TRUE))[1]
}

links_path <- find_file(file.path("07_conservation_alignment", "direct_cross_genome_candidate_links.csv"))
if (is.na(links_path)) links_path <- find_file("direct_cross_genome_candidate_links.csv")
if (is.na(links_path)) stop("Cannot find direct_cross_genome_candidate_links.csv")
links_raw <- fread(links_path, showProgress = FALSE)

ig_path <- find_file(file.path("03_intergenic", "intergenic_regions_all.csv"))
if (is.na(ig_path)) stop("Cannot find intergenic_regions_all.csv")
ig_raw <- fread(ig_path, showProgress = FALSE)

links <- copy(links_raw)
# Restrict to true cross-genome links when these columns exist.
if ("hit_scope" %in% names(links)) links <- links[hit_scope == "cross_genome"]
if (all(c("q_genome_id", "s_genome_id") %in% names(links))) links <- links[q_genome_id != s_genome_id]

# Build a stable context map from Script03. Keep all expected columns, inserting
# NA columns where an annotation field is absent so downstream logic never fails.
required_ctx <- c(
  "genome_id", "intergenic_id", "upstream_locus_tag", "downstream_locus_tag",
  "upstream_gene", "downstream_gene", "upstream_product", "downstream_product",
  "upstream_strand", "downstream_strand", "orientation_class",
  "upstream_feature_type", "downstream_feature_type"
)
ig <- copy(ig_raw)
for (cc in required_ctx) {
  if (!cc %in% names(ig)) ig[, (cc) := NA_character_]
}
ctx <- unique(ig[, ..required_ctx])
ctx[, context_key := normalize_intergenic_id(intergenic_id)]
ctx <- ctx[!is.na(context_key)]
# If any duplicate intergenic IDs occur, collapse to one annotation row.
ctx <- ctx[, lapply(.SD, collapse_mode), by = context_key, .SDcols = setdiff(names(ctx), "context_key")]
write_table(ctx, "candidate_context_map_used_for_synteny_qc.csv")
ctx_keys <- unique(ctx$context_key)

# Try all plausible query/subject key pairs and choose the one with best recovery.
key_pair_candidates <- list(
  c("q_intergenic_id", "s_intergenic_id"),
  c("primary_intergenic_id", "partner_intergenic_id"),
  c("qseqid", "sseqid"),
  c("primary_blast_id", "partner_blast_id"),
  c("q_candidate_id", "s_candidate_id"),
  c("query_candidate_id", "subject_candidate_id")
)
key_diag <- rbindlist(lapply(key_pair_candidates, function(pair) {
  qcol <- pair[1]; scol <- pair[2]
  if (!all(pair %in% names(links))) {
    return(data.table(q_key_col = qcol, s_key_col = scol, available = FALSE,
                      n_links = nrow(links), q_match = NA_integer_, s_match = NA_integer_,
                      both_match = NA_integer_, pct_both_match = NA_real_))
  }
  qkey <- normalize_intergenic_id(links[[qcol]])
  skey <- normalize_intergenic_id(links[[scol]])
  qm <- qkey %in% ctx_keys
  sm <- skey %in% ctx_keys
  data.table(q_key_col = qcol, s_key_col = scol, available = TRUE,
             n_links = nrow(links), q_match = sum(qm, na.rm = TRUE),
             s_match = sum(sm, na.rm = TRUE), both_match = sum(qm & sm, na.rm = TRUE),
             pct_both_match = pct(sum(qm & sm, na.rm = TRUE), nrow(links)))
}), fill = TRUE)
setorder(key_diag, -available, -both_match, -q_match, -s_match)
write_table(key_diag, "10f_key_match_diagnostics.csv")

usable_diag <- key_diag[available == TRUE & both_match > 0]
if (!nrow(usable_diag)) {
  # Still write transparent empty outputs rather than silently producing nonsense.
  empty_overall <- data.table(
    n_cross_genome_links = nrow(links),
    n_links_with_query_context = 0L,
    n_links_with_subject_context = 0L,
    n_links_with_both_context = 0L,
    n_any_flanking_context_consistent = 0L,
    pct_any_flanking_context_consistent_among_context_present = NA_real_,
    n_strong_synteny_proxy = 0L,
    n_moderate_synteny_proxy = 0L,
    n_orientation_concordant = 0L,
    pct_orientation_concordant_among_context_present = NA_real_
  )
  write_table(empty_overall, "overall_synteny_context_consistency_summary.csv")
  write_table(data.table(synteny_context_qc_class = "context_missing", n_links = nrow(links), pct_links = 100),
              "synteny_context_qc_class_summary.csv")
  run_config <- data.table(
    script = SCRIPT_NAME, project_dir = PROJECT_DIR, output_root = OUTPUT_ROOT,
    links_path = links_path, intergenic_path = ig_path,
    q_key_col_used = NA_character_, s_key_col_used = NA_character_,
    n_links_input = nrow(links_raw), n_links_cross_genome = nrow(links),
    n_links_output = nrow(links), n_query_context = 0L, n_subject_context = 0L,
    n_both_context = 0L, run_started = as.character(RUN_STARTED),
    run_finished = as.character(Sys.time()),
    status = "no candidate key pair mapped to Script03 intergenic context",
    claim_boundary = "flanking-context/synteny-proxy QC only; not functional validation"
  )
  write_table(run_config, "10f_run_config.csv")
  stop("10F could not map any tested link-key pair to Script03 intergenic_id. See 10f_key_match_diagnostics.csv.")
}
chosen <- usable_diag[1]
q_key_col <- chosen$q_key_col
s_key_col <- chosen$s_key_col
message("10F REDO7 using q key: ", q_key_col, " and s key: ", s_key_col,
        " (both-context match = ", chosen$both_match, "/", chosen$n_links, ")")

links[, q_context_key := normalize_intergenic_id(get(q_key_col))]
links[, s_context_key := normalize_intergenic_id(get(s_key_col))]

qctx <- copy(ctx)
setnames(qctx, setdiff(names(qctx), "context_key"), paste0("q_ctx_", setdiff(names(qctx), "context_key")))
sctx <- copy(ctx)
setnames(sctx, setdiff(names(sctx), "context_key"), paste0("s_ctx_", setdiff(names(sctx), "context_key")))

links2 <- merge(links, qctx, by.x = "q_context_key", by.y = "context_key", all.x = TRUE, allow.cartesian = FALSE)
links2 <- merge(links2, sctx, by.x = "s_context_key", by.y = "context_key", all.x = TRUE, allow.cartesian = FALSE)

# Context presence.
links2[, query_context_present := !is.na(q_ctx_genome_id)]
links2[, subject_context_present := !is.na(s_ctx_genome_id)]
links2[, both_context_present := query_context_present & subject_context_present]

# Conservative flanking-context proxy indicators.
links2[, upstream_locus_tag_exact := exact_concord_raw(q_ctx_upstream_locus_tag, s_ctx_upstream_locus_tag)]
links2[, downstream_locus_tag_exact := exact_concord_raw(q_ctx_downstream_locus_tag, s_ctx_downstream_locus_tag)]
links2[, upstream_gene_exact := exact_concord_words(q_ctx_upstream_gene, s_ctx_upstream_gene)]
links2[, downstream_gene_exact := exact_concord_words(q_ctx_downstream_gene, s_ctx_downstream_gene)]
links2[, upstream_product_partial := partial_token_concord(q_ctx_upstream_product, s_ctx_upstream_product)]
links2[, downstream_product_partial := partial_token_concord(q_ctx_downstream_product, s_ctx_downstream_product)]
links2[, orientation_class_concordant := exact_concord_raw(q_ctx_orientation_class, s_ctx_orientation_class)]
links2[, upstream_strand_concordant := exact_concord_raw(q_ctx_upstream_strand, s_ctx_upstream_strand)]
links2[, downstream_strand_concordant := exact_concord_raw(q_ctx_downstream_strand, s_ctx_downstream_strand)]
links2[, strand_pattern_concordant := upstream_strand_concordant & downstream_strand_concordant]

links2[, any_gene_concordant := upstream_gene_exact | downstream_gene_exact]
links2[, any_locus_tag_concordant := upstream_locus_tag_exact | downstream_locus_tag_exact]
links2[, any_product_context_consistent := upstream_product_partial | downstream_product_partial]
links2[, both_flanks_product_consistent := upstream_product_partial & downstream_product_partial]
links2[, any_flanking_context_consistent := any_gene_concordant | any_product_context_consistent]
links2[, two_flank_context_consistent := (upstream_gene_exact | upstream_product_partial) &
                                        (downstream_gene_exact | downstream_product_partial)]

# Hierarchical QC classes. Locus tags are strain-specific and are not required
# for strong support. Strong = two flanks plus orientation/strand pattern.
links2[, strong_synteny_proxy := both_context_present & two_flank_context_consistent &
         (orientation_class_concordant | strand_pattern_concordant)]
links2[, moderate_synteny_proxy := both_context_present & !strong_synteny_proxy & any_flanking_context_consistent]
links2[, weak_orientation_only_proxy := both_context_present & !strong_synteny_proxy &
         !moderate_synteny_proxy & (orientation_class_concordant | strand_pattern_concordant)]

# Assign QC classes without relying on data.table's in-scope column lookup in i.
# Some data.table versions/environments can misinterpret DT[!logical_col] when the
# column name is not found in the calling scope. Build the class vector explicitly
# from links2[[...]] so the script is robust across R/data.table versions.
qc_class <- rep("context_present_no_flank_support", nrow(links2))

both_ctx <- as.logical(links2[["both_context_present"]])
both_ctx[is.na(both_ctx)] <- FALSE

weak_proxy <- as.logical(links2[["weak_orientation_only_proxy"]])
weak_proxy[is.na(weak_proxy)] <- FALSE

moderate_proxy <- as.logical(links2[["moderate_synteny_proxy"]])
moderate_proxy[is.na(moderate_proxy)] <- FALSE

strong_proxy <- as.logical(links2[["strong_synteny_proxy"]])
strong_proxy[is.na(strong_proxy)] <- FALSE

qc_class[!both_ctx] <- "context_missing"
qc_class[both_ctx & weak_proxy] <- "weak_orientation_or_strand_only"
qc_class[both_ctx & moderate_proxy] <- "moderate_one_or_more_flank_context"
qc_class[both_ctx & strong_proxy] <- "strong_two_flank_context_plus_orientation"

links2[, synteny_context_qc_class := qc_class]
rm(qc_class, both_ctx, weak_proxy, moderate_proxy, strong_proxy)

write_table(links2, "cross_genome_candidate_links_with_synteny_context_qc.csv")

overall <- data.table(
  n_cross_genome_links = nrow(links2),
  n_links_with_query_context = sum(links2$query_context_present, na.rm = TRUE),
  n_links_with_subject_context = sum(links2$subject_context_present, na.rm = TRUE),
  n_links_with_both_context = sum(links2$both_context_present, na.rm = TRUE),
  n_any_flanking_context_consistent = sum(links2$any_flanking_context_consistent, na.rm = TRUE),
  pct_any_flanking_context_consistent_among_context_present = pct(sum(links2$any_flanking_context_consistent, na.rm = TRUE), sum(links2$both_context_present, na.rm = TRUE)),
  n_two_flank_context_consistent = sum(links2$two_flank_context_consistent, na.rm = TRUE),
  n_strong_synteny_proxy = sum(links2$strong_synteny_proxy, na.rm = TRUE),
  n_moderate_synteny_proxy = sum(links2$moderate_synteny_proxy, na.rm = TRUE),
  n_orientation_concordant = sum(links2$orientation_class_concordant, na.rm = TRUE),
  pct_orientation_concordant_among_context_present = pct(sum(links2$orientation_class_concordant, na.rm = TRUE), sum(links2$both_context_present, na.rm = TRUE)),
  n_strand_pattern_concordant = sum(links2$strand_pattern_concordant, na.rm = TRUE),
  pct_strand_pattern_concordant_among_context_present = pct(sum(links2$strand_pattern_concordant, na.rm = TRUE), sum(links2$both_context_present, na.rm = TRUE))
)
write_table(overall, "overall_synteny_context_consistency_summary.csv")

class_summary <- links2[, .(n_links = .N), by = synteny_context_qc_class][order(-n_links)]
class_summary[, pct_links := pct(n_links, sum(n_links))]
write_table(class_summary, "synteny_context_qc_class_summary.csv")

if ("candidate_priority_tier" %in% names(links2)) {
  tier_summary <- links2[, .(
    n_links = .N,
    n_both_context_present = sum(both_context_present, na.rm = TRUE),
    n_any_flanking_context_consistent = sum(any_flanking_context_consistent, na.rm = TRUE),
    pct_any_flanking_context_consistent_among_context_present = pct(sum(any_flanking_context_consistent, na.rm = TRUE), sum(both_context_present, na.rm = TRUE)),
    n_strong_synteny_proxy = sum(strong_synteny_proxy, na.rm = TRUE),
    n_moderate_synteny_proxy = sum(moderate_synteny_proxy, na.rm = TRUE)
  ), by = candidate_priority_tier][order(candidate_priority_tier)]
  write_table(tier_summary, "synteny_context_qc_class_by_tier_summary.csv")
}

fam_col <- first_existing(c("repeat_family_id", "primary_repeat_family_id"), names(links2))
if (!is.na(fam_col)) {
  genome_partner_col <- first_existing(c("s_genome_id", "partner_genome_id"), names(links2))
  fam <- links2[, .(
    n_links = .N,
    n_partner_genomes = if (!is.na(genome_partner_col)) uniqueN(get(genome_partner_col), na.rm = TRUE) else NA_integer_,
    n_both_context_present = sum(both_context_present, na.rm = TRUE),
    n_any_flanking_context_consistent = sum(any_flanking_context_consistent, na.rm = TRUE),
    pct_any_flanking_context_consistent_among_context_present = pct(sum(any_flanking_context_consistent, na.rm = TRUE), sum(both_context_present, na.rm = TRUE)),
    n_two_flank_context_consistent = sum(two_flank_context_consistent, na.rm = TRUE),
    n_strong_synteny_proxy = sum(strong_synteny_proxy, na.rm = TRUE),
    n_moderate_synteny_proxy = sum(moderate_synteny_proxy, na.rm = TRUE),
    n_orientation_concordant = sum(orientation_class_concordant, na.rm = TRUE),
    n_strand_pattern_concordant = sum(strand_pattern_concordant, na.rm = TRUE)
  ), by = fam_col]
  setnames(fam, fam_col, "repeat_family_id")
  setorder(fam, -pct_any_flanking_context_consistent_among_context_present, -n_both_context_present, -n_links)
  write_table(fam, "family_synteny_context_consistency_summary.csv")
}

cand_col <- first_existing(c("repeat_candidate_id", "primary_repeat_candidate_id", "candidate_id"), names(links2))
if (!is.na(cand_col)) {
  cand <- links2[, .(
    n_links = .N,
    n_both_context_present = sum(both_context_present, na.rm = TRUE),
    n_any_flanking_context_consistent = sum(any_flanking_context_consistent, na.rm = TRUE),
    pct_any_flanking_context_consistent_among_context_present = pct(sum(any_flanking_context_consistent, na.rm = TRUE), sum(both_context_present, na.rm = TRUE)),
    n_strong_synteny_proxy = sum(strong_synteny_proxy, na.rm = TRUE),
    n_moderate_synteny_proxy = sum(moderate_synteny_proxy, na.rm = TRUE),
    best_synteny_context_qc_class = collapse_mode(synteny_context_qc_class)
  ), by = cand_col]
  setnames(cand, cand_col, "repeat_candidate_id")
  setorder(cand, -n_strong_synteny_proxy, -pct_any_flanking_context_consistent_among_context_present, -n_links)
  write_table(cand, "candidate_synteny_context_consistency_summary.csv")
}

expected_cols <- data.table(
  expected_column = required_ctx,
  present_in_intergenic_table = required_ctx %in% names(ig_raw)
)
write_table(expected_cols, "10f_expected_context_columns_present.csv")

run_config <- data.table(
  script = SCRIPT_NAME,
  project_dir = PROJECT_DIR,
  output_root = OUTPUT_ROOT,
  links_path = links_path,
  intergenic_path = ig_path,
  q_key_col_used = q_key_col,
  s_key_col_used = s_key_col,
  chosen_pair_both_match = chosen$both_match,
  chosen_pair_pct_both_match = chosen$pct_both_match,
  n_links_input = nrow(links_raw),
  n_links_cross_genome = nrow(links),
  n_links_output = nrow(links2),
  n_query_context = overall$n_links_with_query_context,
  n_subject_context = overall$n_links_with_subject_context,
  n_both_context = overall$n_links_with_both_context,
  run_started = as.character(RUN_STARTED),
  run_finished = as.character(Sys.time()),
  status = "completed",
  claim_boundary = "flanking-context/synteny-proxy QC only; not functional validation"
)
write_table(run_config, "10f_run_config.csv")

sink(file.path(REPORT_DIR, "10f_synteny_context_consistency_qc_summary.txt"))
cat("Script:", SCRIPT_NAME, "\n")
cat("Links:", links_path, "\n")
cat("Intergenic context:", ig_path, "\n")
cat("Chosen q key:", q_key_col, "\n")
cat("Chosen s key:", s_key_col, "\n\n")
cat("Key diagnostics:\n")
print(key_diag)
cat("\nOverall summary:\n")
print(overall)
cat("\nClass summary:\n")
print(class_summary)
sink()

message("DONE: ", SCRIPT_NAME)
