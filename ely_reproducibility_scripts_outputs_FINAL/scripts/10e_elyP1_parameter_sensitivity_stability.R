# ==============================================================================
# Ely Paper 1 / Caulobacter repeat atlas
# Script 10E REDO4: parameter-sensitivity and rank-stability analysis
# ------------------------------------------------------------------------------
# Fixes retained from REDO3:
#   The parsed BLAST table from Script04 uses align_bp rather than length and
#   already contains q_genome_id/s_genome_id and q_intergenic_id/s_intergenic_id.
#   Earlier 10E expected an id-map plus a column named length, which produced
#   zero candidates across all BLAST settings. This rewrite detects the available
#   BLAST schema and computes threshold sensitivity directly from the parsed table.
#
# Fix in REDO4:
#   Rank-stability normalization no longer uses data.table::fifelse() with a
#   scalar test and a vector yes-branch. That caused: Length of yes is 169 but
#   must be 1 or length of test (1). REDO4 computes the scalar denominator first
#   and then assigns a vector safely.
#
# Outputs stay compatible with downstream manuscript scripts:
#   tables/blast_threshold_sensitivity_summary.csv
#   tables/hairpin_filter_sensitivity_summary.csv
#   tables/hairpin_candidate_parameter_persistence.csv
#   tables/proximity_window_sensitivity_summary.csv
#   tables/family_quality_weight_rank_stability_summary.csv
#   tables/10e_run_config.csv
# ============================================================================== 

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) stop("Install data.table")
})
library(data.table)

SCRIPT_NAME <- "10e_elyP1_parameter_sensitivity_stability_REDO4.R"
RUN_STARTED <- Sys.time()
PROJECT_DIR <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
OUTPUT_ROOT <- file.path(PROJECT_DIR, "outputs_elyP1_paper1_thesis")
OUT_DIR <- file.path(OUTPUT_ROOT, "10e_parameter_sensitivity_stability")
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
write_table <- function(dt, filename) fwrite(as.data.table(dt), file.path(TABLE_DIR, filename))
first_existing <- function(candidates, names_vec) {
  hit <- intersect(candidates, names_vec)
  if (length(hit)) hit[[1]] else NA_character_
}
num <- function(x) suppressWarnings(as.numeric(x))
truthy <- function(x) {
  if (is.logical(x)) return(x %in% TRUE)
  tolower(as.character(x)) %in% c("true", "t", "1", "yes", "y")
}
jaccard <- function(a, b) {
  a <- unique(na.omit(as.character(a))); b <- unique(na.omit(as.character(b)))
  if (!length(a) && !length(b)) return(NA_real_)
  length(intersect(a, b)) / length(union(a, b))
}
make_union_find <- function(nodes) {
  nodes <- unique(as.character(nodes))
  parent <- setNames(nodes, nodes)
  find <- function(x) {
    x <- as.character(x)
    while (!identical(parent[[x]], x)) {
      parent[[x]] <<- parent[[parent[[x]]]]
      x <- parent[[x]]
    }
    x
  }
  union <- function(a, b) {
    ra <- find(a); rb <- find(b)
    if (!identical(ra, rb)) parent[[rb]] <<- ra
  }
  list(find = find, union = union)
}

run_config <- data.table(
  script = SCRIPT_NAME,
  project_dir = PROJECT_DIR,
  output_root = OUTPUT_ROOT,
  run_started = as.character(RUN_STARTED),
  run_finished = NA_character_,
  blast_schema_note = NA_character_,
  blast_path = NA_character_,
  hairpin_path = NA_character_,
  proximity_path = NA_character_,
  candidate_context_path = NA_character_
)

# ---- 1. BLAST threshold sensitivity -----------------------------------------
blast_sensitivity <- data.table()
blast_path <- find_file(file.path("04_intergenic_repeats", "blast_raw_hits_parsed.csv"))
if (is.na(blast_path)) blast_path <- find_file(file.path("04_intergenic_repeats", "blast_raw_hits.tsv"))

if (!is.na(blast_path)) {
  message("Running BLAST threshold sensitivity from: ", blast_path)
  hits <- fread(blast_path, showProgress = FALSE)
  if (!"qseqid" %in% names(hits) && ncol(hits) >= 12) {
    setnames(hits, seq_len(12), c("qseqid","sseqid","pident","align_bp","mismatch","gapopen","qstart","qend","sstart","send","evalue","bitscore"))
  }
  qid_col <- first_existing(c("q_intergenic_id", "qseqid", "query_id"), names(hits))
  sid_col <- first_existing(c("s_intergenic_id", "sseqid", "subject_id"), names(hits))
  qblast_col <- first_existing(c("qseqid", "query_id"), names(hits))
  sblast_col <- first_existing(c("sseqid", "subject_id"), names(hits))
  qg_col <- first_existing(c("q_genome_id", "q_genome", "query_genome_id"), names(hits))
  sg_col <- first_existing(c("s_genome_id", "s_genome", "subject_genome_id"), names(hits))
  align_col <- first_existing(c("align_bp", "length", "alignment_length", "align_len"), names(hits))
  if (is.na(qid_col) || is.na(sid_col)) stop("BLAST table lacks usable query/subject IDs.")
  if (is.na(align_col)) stop("BLAST table lacks align_bp/length/alignment_length column.")
  if (is.na(qg_col) && !is.na(qblast_col)) {
    hits[, q_genome_id_auto := sub("_.*$", "", get(qblast_col))]
    qg_col <- "q_genome_id_auto"
  }
  if (is.na(sg_col) && !is.na(sblast_col)) {
    hits[, s_genome_id_auto := sub("_.*$", "", get(sblast_col))]
    sg_col <- "s_genome_id_auto"
  }
  if (is.na(qg_col) || is.na(sg_col)) stop("BLAST table lacks q/s genome ids and they could not be parsed.")
  if (!"evalue" %in% names(hits)) hits[, evalue := NA_real_]
  if (!"pident" %in% names(hits)) hits[, pident := NA_real_]
  hits[, q_node := as.character(get(qid_col))]
  hits[, s_node := as.character(get(sid_col))]
  hits[, q_genome_tmp := as.character(get(qg_col))]
  hits[, s_genome_tmp := as.character(get(sg_col))]
  hits[, align_len_tmp := num(get(align_col))]
  hits[, pident_tmp := num(pident)]
  hits[, evalue_tmp := num(evalue)]
  hits <- hits[!is.na(q_node) & !is.na(s_node) & q_node != s_node]
  hits <- hits[!is.na(q_genome_tmp) & !is.na(s_genome_tmp) & q_genome_tmp == s_genome_tmp]
  grid <- CJ(evalue_cutoff = c(1e-3, 1e-5, 1e-10), pident_cutoff = c(75, 80, 85), min_align_bp = c(24L, 30L, 40L))
  res <- vector("list", nrow(grid)); membership <- list()
  for (i in seq_len(nrow(grid))) {
    g <- grid[i]
    sub <- hits[evalue_tmp <= g$evalue_cutoff & pident_tmp >= g$pident_cutoff & align_len_tmp >= g$min_align_bp]
    nodes <- sort(unique(c(sub$q_node, sub$s_node)))
    n_fam <- 0L
    if (length(nodes) && nrow(sub)) {
      uf <- make_union_find(nodes)
      for (j in seq_len(nrow(sub))) uf$union(sub$q_node[j], sub$s_node[j])
      roots <- vapply(nodes, uf$find, character(1))
      fam_sizes <- table(roots)
      n_fam <- sum(fam_sizes >= 2)
    }
    label <- paste0("e", format(g$evalue_cutoff, scientific = TRUE), "_pid", g$pident_cutoff, "_len", g$min_align_bp)
    label <- gsub("\\+", "", gsub("\\.", "", label))
    membership[[label]] <- nodes
    res[[i]] <- cbind(g, data.table(setting_id = label, n_primary_candidates = length(nodes), n_primary_families = n_fam))
  }
  blast_sensitivity <- rbindlist(res)
  default_idx <- which(blast_sensitivity$evalue_cutoff == 1e-5 & blast_sensitivity$pident_cutoff == 80 & blast_sensitivity$min_align_bp == 24L)
  default_label <- if (length(default_idx)) blast_sensitivity$setting_id[default_idx[1]] else blast_sensitivity$setting_id[1]
  blast_sensitivity[, default_setting_id := default_label]
  blast_sensitivity[, jaccard_vs_default := vapply(setting_id, function(s) jaccard(membership[[s]], membership[[default_label]]), numeric(1))]
  run_config[, blast_path := blast_path]
  run_config[, blast_schema_note := paste0("qid=", qid_col, "; sid=", sid_col, "; align=", align_col, "; qgenome=", qg_col, "; sgenome=", sg_col)]
}
write_table(blast_sensitivity, "blast_threshold_sensitivity_summary.csv")

# ---- 2. Hairpin-filter sensitivity ------------------------------------------
hairpin_sensitivity <- data.table()
hp_path <- find_file(file.path("05_hairpin_candidates", "hairpin_candidates_raw_top_windows.csv"))
if (is.na(hp_path)) hp_path <- find_file(file.path("05_hairpin_candidates", "best_hairpin_per_repeat_candidate.csv"))
if (is.na(hp_path)) hp_path <- find_file("hairpin_candidates_raw_top_windows.csv")
if (!is.na(hp_path)) {
  message("Running hairpin threshold sensitivity from: ", hp_path)
  hp <- fread(hp_path, showProgress = FALSE)
  id_col <- first_existing(c("repeat_candidate_id", "candidate_id", "hairpin_candidate_id"), names(hp))
  if (is.na(id_col)) stop("Hairpin table lacks repeat_candidate_id/candidate_id.")
  setnames(hp, id_col, "repeat_candidate_id")
  for (cc in c("stem_bp", "loop_bp", "mismatches", "arm_identity", "stem_gc_fraction")) {
    alt <- switch(cc,
      stem_bp = first_existing(c("stem_bp", "best_stem_bp", "stem_bp_final"), names(hp)),
      loop_bp = first_existing(c("loop_bp", "best_loop_bp", "loop_bp_final"), names(hp)),
      mismatches = first_existing(c("mismatches", "best_mismatches", "mismatches_final"), names(hp)),
      arm_identity = first_existing(c("arm_identity", "best_arm_identity", "arm_identity_final"), names(hp)),
      stem_gc_fraction = first_existing(c("stem_gc_fraction", "best_stem_gc_fraction", "stem_gc_fraction_final"), names(hp))
    )
    if (is.na(alt)) hp[, (cc) := NA_real_] else if (alt != cc) setnames(hp, alt, cc)
    hp[, (cc) := num(get(cc))]
  }
  grid <- CJ(min_stem = c(6L, 8L, 10L, 12L), max_loop = c(10L, 20L), max_mismatch = c(0L, 1L, 2L), min_identity = c(0.75, 0.875), gc_min = c(0.25, 0.40), gc_max = c(0.85, 0.60))
  grid <- grid[gc_min < gc_max]
  res <- vector("list", nrow(grid)); membership <- list()
  for (i in seq_len(nrow(grid))) {
    g <- grid[i]
    ids <- hp[stem_bp >= g$min_stem & loop_bp <= g$max_loop & mismatches <= g$max_mismatch & arm_identity >= g$min_identity & stem_gc_fraction >= g$gc_min & stem_gc_fraction <= g$gc_max, unique(repeat_candidate_id)]
    label <- paste0("stem", g$min_stem, "_loop", g$max_loop, "_mm", g$max_mismatch, "_id", g$min_identity, "_gc", g$gc_min, "-", g$gc_max)
    membership[[label]] <- ids
    res[[i]] <- cbind(g, data.table(setting_id = label, n_candidates = length(ids)))
  }
  hairpin_sensitivity <- rbindlist(res)
  default_label <- grep("stem8_loop20_mm1_id0.875_gc0.25-0.85", names(membership), value = TRUE)
  if (!length(default_label)) default_label <- names(membership)[1]
  default_label <- default_label[1]
  hairpin_sensitivity[, default_setting_id := default_label]
  hairpin_sensitivity[, jaccard_vs_default := vapply(setting_id, function(s) jaccard(membership[[s]], membership[[default_label]]), numeric(1))]
  all_ids <- unique(unlist(membership, use.names = FALSE))
  persist <- data.table(repeat_candidate_id = all_ids)
  persist[, n_settings_retained := vapply(repeat_candidate_id, function(id) sum(vapply(membership, function(x) id %in% x, logical(1))), integer(1))]
  persist[, persistence_fraction := n_settings_retained / length(membership)]
  write_table(persist, "hairpin_candidate_parameter_persistence.csv")
  run_config[, hairpin_path := hp_path]
}
write_table(hairpin_sensitivity, "hairpin_filter_sensitivity_summary.csv")

# ---- 3. Proximity-window sensitivity ----------------------------------------
prox_sensitivity <- data.table()
prox_path <- find_file(file.path("08b_context_proximity_narrowing", "tables", "candidate_hairpin_position_proximity_bands.csv"))
if (is.na(prox_path)) prox_path <- find_file(file.path("09_structure_context_prioritization", "tables", "candidate_structure_context_prioritization_all.csv"))
if (!is.na(prox_path)) {
  message("Running proximity window sensitivity from: ", prox_path)
  px <- fread(prox_path, showProgress = FALSE)
  id_col <- first_existing(c("repeat_candidate_id", "candidate_id"), names(px)); if (is.na(id_col)) stop("Proximity table lacks candidate id.")
  if (id_col != "repeat_candidate_id") setnames(px, id_col, "repeat_candidate_id")
  for (cc in c("distance_hairpin_to_upstream_boundary_bp", "distance_hairpin_to_downstream_boundary_bp", "upstream_strand", "downstream_strand")) if (!cc %in% names(px)) px[, (cc) := NA]
  px[, distance_hairpin_to_upstream_boundary_bp := num(distance_hairpin_to_upstream_boundary_bp)]
  px[, distance_hairpin_to_downstream_boundary_bp := num(distance_hairpin_to_downstream_boundary_bp)]
  grid <- CJ(window_3p = c(30L, 50L, 75L), window_5p = c(60L, 100L, 150L), window_local = c(150L, 250L, 500L))
  res <- vector("list", nrow(grid)); membership <- list()
  for (i in seq_len(nrow(grid))) {
    g <- grid[i]
    tmp <- copy(px)
    tmp[, class_3p := (upstream_strand == "+" & distance_hairpin_to_upstream_boundary_bp <= g$window_3p) | (downstream_strand == "-" & distance_hairpin_to_downstream_boundary_bp <= g$window_3p)]
    tmp[, class_5p := (downstream_strand == "+" & distance_hairpin_to_downstream_boundary_bp <= g$window_5p) | (upstream_strand == "-" & distance_hairpin_to_upstream_boundary_bp <= g$window_5p)]
    tmp[, class_local := pmin(distance_hairpin_to_upstream_boundary_bp, distance_hairpin_to_downstream_boundary_bp, na.rm = TRUE) <= g$window_local]
    ids <- tmp[(class_3p %in% TRUE) | (class_5p %in% TRUE) | (class_local %in% TRUE), unique(repeat_candidate_id)]
    label <- paste0("w3p", g$window_3p, "_w5p", g$window_5p, "_local", g$window_local)
    membership[[label]] <- ids
    res[[i]] <- cbind(g, data.table(setting_id = label, n_candidates = length(ids), n_3p = tmp[class_3p %in% TRUE, uniqueN(repeat_candidate_id)], n_5p = tmp[class_5p %in% TRUE, uniqueN(repeat_candidate_id)], n_local = tmp[class_local %in% TRUE, uniqueN(repeat_candidate_id)]))
  }
  prox_sensitivity <- rbindlist(res)
  default_label <- grep("w3p50_w5p100_local250", names(membership), value = TRUE)
  if (!length(default_label)) default_label <- names(membership)[1]
  prox_sensitivity[, default_setting_id := default_label[1]]
  prox_sensitivity[, jaccard_vs_default := vapply(setting_id, function(s) jaccard(membership[[s]], membership[[default_label[1]]]), numeric(1))]
  run_config[, proximity_path := prox_path]
}
write_table(prox_sensitivity, "proximity_window_sensitivity_summary.csv")

# ---- 4. Family quality-weight rank stability --------------------------------
rank_stability <- data.table()
ctx_path <- find_file(file.path("09_structure_context_prioritization", "tables", "candidate_structure_context_prioritization_all.csv"))
if (!is.na(ctx_path)) {
  message("Running family quality rank stability from: ", ctx_path)
  mp <- fread(ctx_path, showProgress = FALSE)
  if (!"repeat_family_id" %in% names(mp)) stop("Candidate context table lacks repeat_family_id.")
  if (!"repeat_candidate_id" %in% names(mp)) mp[, repeat_candidate_id := paste0(repeat_family_id, "_", seq_len(.N))]
  if (!"main_interpretation_ready" %in% names(mp)) mp[, main_interpretation_ready := FALSE]
  if (!"structure_context_priority_tier" %in% names(mp)) mp[, structure_context_priority_tier := NA_character_]
  if (!"class_A_structure_position" %in% names(mp)) mp[, class_A_structure_position := FALSE]
  if (!"total_genomes_with_direct_support" %in% names(mp)) mp[, total_genomes_with_direct_support := 1]
  fam <- mp[, .(
    n_candidates = uniqueN(repeat_candidate_id),
    sc_tier1 = sum(truthy(class_A_structure_position) | grepl("tier[_ ]?1|SC[_ ]?Tier[_ ]?1", as.character(structure_context_priority_tier), ignore.case = TRUE), na.rm = TRUE),
    ready = sum(truthy(main_interpretation_ready), na.rm = TRUE),
    max_partner_genomes = suppressWarnings(max(num(total_genomes_with_direct_support), na.rm = TRUE))
  ), by = repeat_family_id]
  fam[!is.finite(max_partner_genomes), max_partner_genomes := 0]
  fam[, tier1_density := fifelse(n_candidates > 0, sc_tier1 / n_candidates, 0)]
  fam[, ready_density := fifelse(n_candidates > 0, ready / n_candidates, 0)]

  # data.table::fifelse() requires the yes/no branches to be length 1 or the
  # same length as the test. Here the test is scalar but the desired output is
  # a family-level vector, so compute the scalar denominator first and assign
  # with ordinary if/else logic.
  max_partner_denominator <- suppressWarnings(max(fam$max_partner_genomes, na.rm = TRUE))
  if (!is.finite(max_partner_denominator) || is.na(max_partner_denominator) || max_partner_denominator <= 0) {
    fam[, norm_partner_span := 0]
  } else {
    fam[, norm_partner_span := max_partner_genomes / max_partner_denominator]
  }
  fam[!is.finite(norm_partner_span) | is.na(norm_partner_span), norm_partner_span := 0]
  weights <- data.table(setting_id = c("default_50_25_25", "structure_60_20_20", "balanced_33_33_33"), w_tier1 = c(0.50, 0.60, 1/3), w_ready = c(0.25, 0.20, 1/3), w_partner = c(0.25, 0.20, 1/3))
  ranks <- list()
  for (i in seq_len(nrow(weights))) {
    w <- weights[i]
    tmp <- copy(fam)
    tmp[, quality_index := w$w_tier1 * tier1_density + w$w_ready * ready_density + w$w_partner * norm_partner_span]
    setorder(tmp, -quality_index, repeat_family_id)
    tmp[, rank := seq_len(.N)]
    ranks[[w$setting_id]] <- tmp[, .(repeat_family_id, rank, quality_index)]
  }
  default <- ranks[["default_50_25_25"]]
  rank_stability <- rbindlist(lapply(names(ranks), function(s) {
    r <- merge(default, ranks[[s]], by = "repeat_family_id", suffixes = c("_default", "_setting"))
    data.table(setting_id = s,
               spearman_rho = suppressWarnings(cor(r$rank_default, r$rank_setting, method = "spearman", use = "complete.obs")),
               kendall_tau = suppressWarnings(cor(r$rank_default, r$rank_setting, method = "kendall", use = "complete.obs")),
               top10_overlap = length(intersect(default[rank <= 10, repeat_family_id], ranks[[s]][rank <= 10, repeat_family_id])),
               top25_overlap = length(intersect(default[rank <= 25, repeat_family_id], ranks[[s]][rank <= 25, repeat_family_id])))
  }))
  run_config[, candidate_context_path := ctx_path]
}
write_table(rank_stability, "family_quality_weight_rank_stability_summary.csv")

run_config[, run_finished := as.character(Sys.time())]
write_table(run_config, "10e_run_config.csv")

sink(file.path(REPORT_DIR, "10e_parameter_sensitivity_stability_summary.txt"))
cat("Script:", SCRIPT_NAME, "\n")
cat("Started:", as.character(RUN_STARTED), "\n")
cat("Finished:", as.character(Sys.time()), "\n\n")
cat("BLAST rows:", nrow(blast_sensitivity), "\n")
cat("Hairpin rows:", nrow(hairpin_sensitivity), "\n")
cat("Proximity rows:", nrow(prox_sensitivity), "\n")
cat("Rank-stability rows:", nrow(rank_stability), "\n")
sink()
message("DONE: ", SCRIPT_NAME)
