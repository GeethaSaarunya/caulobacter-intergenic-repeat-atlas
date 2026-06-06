# ==============================================================================
# Ely Paper 1 / Caulobacter repeat atlas
# Script 10A: composition-aware dinucleotide-shuffle null model for recurrence
#             and hairpin tiers
# ------------------------------------------------------------------------------
# Reviewer potato addressed:
#   "High-GC Caulobacter intergenic sequence may generate recurrence and
#    hairpin-compatible windows by chance. Calibrate observed counts against
#    dinucleotide-preserving shuffles and low-complexity masked BLAST."
#
# What this script does with real data only:
#   1. Reads Script 03 intergenic regions with sequences.
#   2. Generates exact dinucleotide-preserving shuffles for each intergenic region
#      using a randomized Eulerian-trail procedure.
#   3. Re-runs self-BLAST on each shuffled replicate using DUST masking.
#   4. Reconstructs within-genome recurrent candidate nodes and families.
#   5. Runs the same geometric hairpin screen on shuffled primary candidates.
#   6. Compares observed counts from Scripts 04-06/09 against the null.
#   7. Writes manuscript-ready calibration tables and no mock figures.
#
# Run from the project root, e.g. ~/Desktop/Ely, after Scripts 00-09.
# Required external tools: BLAST+ makeblastdb and blastn.
# Optional speed control: Sys.setenv(ELYP1_NULL_N_REPS = "100")
# ==============================================================================
suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) stop("Install data.table")
})
library(data.table)

SCRIPT_NAME <- "10a_elyP1_compositional_null_dinucleotide_shuffle_selfblast.R"
RUN_STARTED <- Sys.time()
PROJECT_DIR <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
OUTPUT_ROOT <- file.path(PROJECT_DIR, "outputs_elyP1_paper1_thesis")
OUT_DIR <- file.path(OUTPUT_ROOT, "10a_compositional_null_dinucleotide_shuffle")
FASTA_DIR <- file.path(OUT_DIR, "shuffled_fastas")
BLAST_DIR <- file.path(OUT_DIR, "blast_work")
TABLE_DIR <- file.path(OUT_DIR, "tables")
REPORT_DIR <- file.path(OUT_DIR, "reports")
for (d in c(OUT_DIR, FASTA_DIR, BLAST_DIR, TABLE_DIR, REPORT_DIR)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

get_env_int <- function(x, default) {
  y <- Sys.getenv(x, unset = NA_character_)
  if (is.na(y) || !nzchar(y)) return(default)
  out <- suppressWarnings(as.integer(y))
  if (is.na(out)) default else out
}
get_env_num <- function(x, default) {
  y <- Sys.getenv(x, unset = NA_character_)
  if (is.na(y) || !nzchar(y)) return(default)
  out <- suppressWarnings(as.numeric(y))
  if (is.na(out)) default else out
}
get_env_chr <- function(x, default) {
  y <- Sys.getenv(x, unset = NA_character_)
  if (is.na(y) || !nzchar(y)) default else y
}
get_env_logical <- function(x, default) {
  y <- tolower(Sys.getenv(x, unset = NA_character_))
  if (is.na(y) || !nzchar(y)) return(default)
  y %in% c("1", "true", "t", "yes", "y")
}

N_REPS <- get_env_int("ELYP1_NULL_N_REPS", 100L)
SET_SEED <- get_env_int("ELYP1_NULL_SEED", 20260602L)
RUN_BLAST <- get_env_logical("ELYP1_NULL_RUN_BLAST", TRUE)
KEEP_FASTA <- get_env_logical("ELYP1_NULL_KEEP_FASTA", FALSE)

# BLAST thresholds. These are explicit so Supplementary Methods can cite them.
BLAST_TASK <- get_env_chr("ELYP1_NULL_BLAST_TASK", "blastn")
BLAST_EVALUE <- get_env_num("ELYP1_NULL_BLAST_EVALUE", 1e-5)
BLAST_WORD_SIZE <- get_env_int("ELYP1_NULL_BLAST_WORD_SIZE", 11L)
BLAST_MIN_PIDENT <- get_env_num("ELYP1_NULL_BLAST_MIN_PIDENT", 80)
BLAST_MIN_ALIGN_BP <- get_env_int("ELYP1_NULL_BLAST_MIN_ALIGN_BP", 24L)
BLAST_MIN_QCOV <- get_env_num("ELYP1_NULL_BLAST_MIN_QCOV", 0.50)
BLAST_DUST <- get_env_chr("ELYP1_NULL_BLAST_DUST", "yes")
BLAST_SOFT_MASKING <- get_env_chr("ELYP1_NULL_BLAST_SOFT_MASKING", "true")

# Hairpin defaults aligned with Script 05 defaults.
MIN_STEM_BP <- get_env_int("ELYP1_HAIRPIN_MIN_STEM_BP", 6L)
MAX_STEM_BP <- get_env_int("ELYP1_HAIRPIN_MAX_STEM_BP", 16L)
MIN_LOOP_BP <- get_env_int("ELYP1_HAIRPIN_MIN_LOOP_BP", 3L)
MAX_LOOP_BP <- get_env_int("ELYP1_HAIRPIN_MAX_LOOP_BP", 20L)
MAX_MISMATCHES <- get_env_int("ELYP1_HAIRPIN_MAX_MISMATCHES", 2L)
MIN_ARM_IDENTITY <- get_env_num("ELYP1_HAIRPIN_MIN_ARM_IDENTITY", 0.75)
STRINGENT_MIN_STEM_BP <- get_env_int("ELYP1_HAIRPIN_STRINGENT_MIN_STEM_BP", 8L)
STRINGENT_MAX_LOOP_BP <- get_env_int("ELYP1_HAIRPIN_STRINGENT_MAX_LOOP_BP", 20L)
STRINGENT_MAX_MISMATCHES <- get_env_int("ELYP1_HAIRPIN_STRINGENT_MAX_MISMATCHES", 1L)
STRINGENT_MIN_ARM_IDENTITY <- get_env_num("ELYP1_HAIRPIN_STRINGENT_MIN_ARM_IDENTITY", 0.875)
STRINGENT_MIN_STEM_GC <- get_env_num("ELYP1_HAIRPIN_STRINGENT_MIN_STEM_GC", 0.25)
STRINGENT_MAX_STEM_GC <- get_env_num("ELYP1_HAIRPIN_STRINGENT_MAX_STEM_GC", 0.85)
MIN_WINDOW_ENTROPY <- get_env_num("ELYP1_HAIRPIN_MIN_WINDOW_ENTROPY", 1.00)
MAX_HOMOPOLYMER_FRACTION <- get_env_num("ELYP1_HAIRPIN_MAX_HOMOPOLYMER_FRACTION", 0.70)
MAX_SCAN_SEQ_BP <- get_env_int("ELYP1_HAIRPIN_MAX_SCAN_SEQ_BP", 1000L)

message2 <- function(...) message(sprintf(...))
write_table <- function(dt, filename) {
  data.table::fwrite(dt, file.path(TABLE_DIR, filename))
}
find_file <- function(filename, roots = c(OUTPUT_ROOT, PROJECT_DIR, "/mnt/data")) {
  hits <- unique(c(file.path(roots, filename), list.files(roots, pattern = paste0("^", basename(filename), "$"), recursive = TRUE, full.names = TRUE)))
  hits <- hits[file.exists(hits)]
  if (length(hits) == 0L) return(NA_character_)
  normalizePath(hits[[1]], winslash = "/", mustWork = TRUE)
}
find_exe <- function(exe) {
  from_path <- Sys.which(exe)
  if (nzchar(from_path)) return(unname(from_path))
  dirs <- c(Sys.getenv("ELYP1_BLAST_BIN_DIR", unset = ""), Sys.getenv("ELYP1_BLAST_DIR", unset = ""),
            file.path(PROJECT_DIR, "ncbi-blast-2.16.0+", "bin"), file.path(PROJECT_DIR, "ncbi-blast-2.16.0+"))
  dirs <- dirs[nzchar(dirs)]
  hits <- file.path(dirs, exe)
  hits <- hits[file.exists(hits)]
  if (length(hits) == 0L) return(NA_character_)
  normalizePath(hits[[1]], winslash = "/", mustWork = TRUE)
}

sanitize_seq <- function(x) {
  y <- toupper(gsub("[^ACGT]", "N", as.character(x)))
  y
}
wrap_fasta <- function(seq, width = 80L) {
  n <- nchar(seq)
  if (n == 0L) return("")
  starts <- seq.int(1L, n, by = width)
  paste(substring(seq, starts, pmin(starts + width - 1L, n)), collapse = "\n")
}
write_fasta_dt <- function(dt, path, id_col = "shuffle_id", seq_col = "sequence") {
  con <- file(path, open = "wt")
  on.exit(close(con), add = TRUE)
  for (i in seq_len(nrow(dt))) {
    writeLines(paste0(">", dt[[id_col]][i]), con)
    writeLines(wrap_fasta(dt[[seq_col]][i]), con)
  }
  path
}

# Exact dinucleotide-preserving shuffle via randomized Eulerian trail.
# It preserves every dinucleotide count exactly when all edges are consumed.
shuffle_dinuc_exact <- function(seq, max_attempts = 25L) {
  seq <- sanitize_seq(seq)
  chars <- strsplit(seq, "", fixed = TRUE)[[1]]
  n <- length(chars)
  if (n <= 2L || any(!chars %in% c("A", "C", "G", "T"))) return(seq)
  from <- chars[-n]
  to <- chars[-1]
  start <- chars[1]
  for (attempt in seq_len(max_attempts)) {
    adj <- split(to, from)
    adj <- lapply(adj, sample, length)
    stack <- start
    path <- character(0)
    while (length(stack) > 0L) {
      v <- stack[length(stack)]
      if (!is.null(adj[[v]]) && length(adj[[v]]) > 0L) {
        nxt <- adj[[v]][length(adj[[v]])]
        adj[[v]] <- adj[[v]][-length(adj[[v]])]
        stack <- c(stack, nxt)
      } else {
        path <- c(path, v)
        stack <- stack[-length(stack)]
      }
    }
    out <- paste(rev(path), collapse = "")
    if (nchar(out) == n) return(out)
  }
  warning("Dinucleotide shuffle failed after attempts; returning original sequence for one region.")
  seq
}

dinuc_key <- function(seq) {
  s <- strsplit(sanitize_seq(seq), "", fixed = TRUE)[[1]]
  if (length(s) < 2L) return("")
  d <- paste0(s[-length(s)], s[-1])
  paste(sort(table(d)), collapse = ";")
}

gc_fraction <- function(x) {
  chars <- strsplit(sanitize_seq(x), "", fixed = TRUE)[[1]]
  chars <- chars[chars %in% c("A", "C", "G", "T")]
  if (!length(chars)) return(NA_real_)
  mean(chars %in% c("G", "C"))
}
revcomp_dna <- function(x) {
  chars <- strsplit(sanitize_seq(x), "", fixed = TRUE)[[1]]
  paste(rev(chartr("ACGTN", "TGCAN", chars)), collapse = "")
}
count_mismatches <- function(a, b) {
  aa <- strsplit(a, "", fixed = TRUE)[[1]]
  bb <- strsplit(b, "", fixed = TRUE)[[1]]
  if (length(aa) != length(bb)) return(Inf)
  sum(aa != bb | !(aa %in% c("A", "C", "G", "T")) | !(bb %in% c("A", "C", "G", "T")))
}
shannon_entropy_dna <- function(x) {
  chars <- strsplit(sanitize_seq(x), "", fixed = TRUE)[[1]]
  chars <- chars[chars %in% c("A", "C", "G", "T")]
  if (!length(chars)) return(0)
  p <- table(chars) / length(chars)
  as.numeric(-sum(p * log2(p)))
}
max_homopolymer_fraction <- function(x) {
  chars <- strsplit(sanitize_seq(x), "", fixed = TRUE)[[1]]
  if (!length(chars)) return(1)
  max(rle(chars)$lengths) / length(chars)
}

scan_one_best_hairpin <- function(seq) {
  seq <- sanitize_seq(seq)
  if (MAX_SCAN_SEQ_BP > 0L && nchar(seq) > MAX_SCAN_SEQ_BP) seq <- substr(seq, 1L, MAX_SCAN_SEQ_BP)
  n <- nchar(seq)
  if (is.na(n) || n < (2L * MIN_STEM_BP + MIN_LOOP_BP)) {
    return(list(has_permissive = FALSE, has_stringent = FALSE, best_score = NA_real_))
  }
  best_score <- -Inf
  has_perm <- FALSE
  has_str <- FALSE
  max_stem_here <- min(MAX_STEM_BP, floor((n - MIN_LOOP_BP) / 2L))
  for (stem_len in seq.int(MIN_STEM_BP, max_stem_here)) {
    for (loop_len in seq.int(MIN_LOOP_BP, MAX_LOOP_BP)) {
      total_len <- 2L * stem_len + loop_len
      if (total_len > n) next
      for (start_pos in seq_len(n - total_len + 1L)) {
        left <- substr(seq, start_pos, start_pos + stem_len - 1L)
        loop_start <- start_pos + stem_len
        right_start <- loop_start + loop_len
        right <- substr(seq, right_start, right_start + stem_len - 1L)
        rc_right <- revcomp_dna(right)
        mm <- count_mismatches(left, rc_right)
        if (!is.finite(mm) || mm > MAX_MISMATCHES) next
        ident <- (stem_len - mm) / stem_len
        if (ident < MIN_ARM_IDENTITY) next
        window <- substr(seq, start_pos, right_start + stem_len - 1L)
        ent <- shannon_entropy_dna(window)
        hp <- max_homopolymer_fraction(window)
        if (ent < MIN_WINDOW_ENTROPY || hp > MAX_HOMOPOLYMER_FRACTION) next
        stem_gc <- gc_fraction(paste0(left, right))
        score <- stem_len * ident + 2 * stem_len - 2.5 * mm - 0.05 * loop_len + ifelse(is.na(stem_gc), 0, stem_gc) + 0.2 * ent
        has_perm <- TRUE
        if (score > best_score) best_score <- score
        if (stem_len >= STRINGENT_MIN_STEM_BP && loop_len <= STRINGENT_MAX_LOOP_BP &&
            mm <= STRINGENT_MAX_MISMATCHES && ident >= STRINGENT_MIN_ARM_IDENTITY &&
            !is.na(stem_gc) && stem_gc >= STRINGENT_MIN_STEM_GC && stem_gc <= STRINGENT_MAX_STEM_GC) {
          has_str <- TRUE
        }
      }
    }
  }
  list(has_permissive = has_perm, has_stringent = has_str, best_score = ifelse(is.finite(best_score), best_score, NA_real_))
}

make_union_find <- function(nodes) {
  parent <- setNames(nodes, nodes)
  find <- function(x) {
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
  list(find = find, union = union, parent_env = environment())
}

parse_blast_and_count <- function(blast_tsv, id_map) {
  if (!file.exists(blast_tsv) || file.info(blast_tsv)$size == 0) {
    return(list(summary = data.table(n_primary_candidates = 0L, n_primary_families = 0L, n_filtered_edges = 0L), primary_ids = character()))
  }
  hits <- fread(blast_tsv, sep = "\t", header = FALSE, showProgress = FALSE)
  setnames(hits, c("qseqid", "sseqid", "pident", "length", "mismatch", "gapopen", "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qlen", "slen"))
  hits <- hits[qseqid != sseqid]
  hits[, qcov := length / pmax(qlen, 1)]
  hits <- hits[evalue <= BLAST_EVALUE & pident >= BLAST_MIN_PIDENT & length >= BLAST_MIN_ALIGN_BP & qcov >= BLAST_MIN_QCOV]
  if (!nrow(hits)) return(list(summary = data.table(n_primary_candidates = 0L, n_primary_families = 0L, n_filtered_edges = 0L), primary_ids = character()))
  id_lookup <- id_map[, .(shuffle_id, genome_id, intergenic_id)]
  hits <- merge(hits, id_lookup, by.x = "qseqid", by.y = "shuffle_id", all.x = TRUE)
  setnames(hits, c("genome_id", "intergenic_id"), c("q_genome", "q_intergenic_id"))
  hits <- merge(hits, id_lookup, by.x = "sseqid", by.y = "shuffle_id", all.x = TRUE)
  setnames(hits, c("genome_id", "intergenic_id"), c("s_genome", "s_intergenic_id"))
  within <- hits[!is.na(q_genome) & !is.na(s_genome) & q_genome == s_genome]
  if (!nrow(within)) return(list(summary = data.table(n_primary_candidates = 0L, n_primary_families = 0L, n_filtered_edges = nrow(hits)), primary_ids = character()))
  primary_ids <- sort(unique(c(within$qseqid, within$sseqid)))
  uf <- make_union_find(primary_ids)
  for (i in seq_len(nrow(within))) uf$union(within$qseqid[i], within$sseqid[i])
  roots <- vapply(primary_ids, uf$find, character(1))
  n_fam <- length(unique(roots))
  list(summary = data.table(n_primary_candidates = length(primary_ids), n_primary_families = n_fam, n_filtered_edges = nrow(hits), n_within_edges = nrow(within)), primary_ids = primary_ids)
}

# ---- Load real intergenic opportunity space ---------------------------------
input_intergenic <- find_file(file.path("03_intergenic", "intergenic_regions_all.csv"))
if (is.na(input_intergenic)) stop("Cannot find Script 03 intergenic_regions_all.csv. Run Scripts 00-03 first.")
intergenic <- fread(input_intergenic, showProgress = FALSE)
if (!"sequence" %in% names(intergenic)) stop("intergenic_regions_all.csv must contain a sequence column for dinucleotide shuffling.")
for (cc in c("genome_id", "intergenic_id")) if (!cc %in% names(intergenic)) stop("Missing required column: ", cc)
intergenic[, sequence := sanitize_seq(sequence)]
intergenic <- intergenic[nchar(sequence) >= 2]
intergenic[, original_gc := vapply(sequence, gc_fraction, numeric(1))]
intergenic[, original_len := nchar(sequence)]
set.seed(SET_SEED)

# ---- Observed counts from real pipeline outputs -----------------------------
read_optional <- function(path) if (!is.na(path) && file.exists(path)) fread(path, showProgress = FALSE) else data.table()
obs_primary <- read_optional(find_file(file.path("04_intergenic_repeats", "intergenic_repeat_candidates_primary.csv")))
obs_perm <- read_optional(find_file(file.path("05_hairpin_candidates", "hairpin_candidates_permissive.csv")))
obs_stringent <- read_optional(find_file(file.path("05_hairpin_candidates", "hairpin_candidates_stringent.csv")))
obs_sc <- read_optional(find_file(file.path("09_structure_context_prioritization", "tables", "candidate_structure_context_prioritization_all.csv")))

obs_counts <- data.table(
  layer = c("primary_recurrent_candidates", "permissive_hairpin_candidates", "stringent_hairpin_candidates", "structure_context_candidates"),
  observed_count = c(
    if (nrow(obs_primary)) nrow(obs_primary) else NA_integer_,
    if (nrow(obs_perm)) length(unique(obs_perm$repeat_candidate_id)) else NA_integer_,
    if (nrow(obs_stringent)) length(unique(obs_stringent$repeat_candidate_id)) else NA_integer_,
    if (nrow(obs_sc)) nrow(obs_sc) else NA_integer_
  ),
  observed_source = c("Script04 primary table", "Script05 permissive hairpin table", "Script05 stringent hairpin table", "Script09 final prioritization")
)
write_table(obs_counts, "observed_layer_counts.csv")

# ---- BLAST availability ------------------------------------------------------
makeblastdb <- find_exe("makeblastdb")
blastn <- find_exe("blastn")
if (RUN_BLAST && (is.na(makeblastdb) || is.na(blastn))) {
  stop("BLAST+ tools not found. Set ELYP1_BLAST_BIN_DIR or put makeblastdb/blastn on PATH.")
}

run_config <- data.table(
  parameter = c("script", "run_started", "project_dir", "output_root", "n_reps", "seed", "run_blast", "blast_task", "blast_evalue", "blast_word_size", "blast_min_pident", "blast_min_align_bp", "blast_min_qcov", "blast_dust", "blast_soft_masking", "min_stem_bp", "max_stem_bp", "min_loop_bp", "max_loop_bp", "stringent_min_stem_bp"),
  value = as.character(c(SCRIPT_NAME, RUN_STARTED, PROJECT_DIR, OUTPUT_ROOT, N_REPS, SET_SEED, RUN_BLAST, BLAST_TASK, BLAST_EVALUE, BLAST_WORD_SIZE, BLAST_MIN_PIDENT, BLAST_MIN_ALIGN_BP, BLAST_MIN_QCOV, BLAST_DUST, BLAST_SOFT_MASKING, MIN_STEM_BP, MAX_STEM_BP, MIN_LOOP_BP, MAX_LOOP_BP, STRINGENT_MIN_STEM_BP))
)
write_table(run_config, "10a_run_config.csv")

# ---- Null replicates ---------------------------------------------------------
all_rep_summaries <- list()
shuffle_qc_list <- list()

for (rr in seq_len(N_REPS)) {
  message2("Running dinucleotide null replicate %d/%d", rr, N_REPS)
  rep_tag <- sprintf("rep%03d", rr)
  shuffled <- copy(intergenic)
  shuffled[, shuffle_sequence := vapply(sequence, shuffle_dinuc_exact, character(1))]
  shuffled[, shuffle_id := paste(rep_tag, genome_id, intergenic_id, sep = "|")]
  shuffled[, shuffle_gc := vapply(shuffle_sequence, gc_fraction, numeric(1))]
  shuffled[, shuffle_len := nchar(shuffle_sequence)]
  qc <- shuffled[, .(
    replicate = rep_tag,
    n_regions = .N,
    n_length_mismatch = sum(original_len != shuffle_len, na.rm = TRUE),
    max_abs_gc_delta = max(abs(original_gc - shuffle_gc), na.rm = TRUE)
  )]
  shuffle_qc_list[[rr]] <- qc

  id_map <- shuffled[, .(shuffle_id, genome_id, intergenic_id, original_len, original_gc)]
  fasta_path <- file.path(FASTA_DIR, paste0(rep_tag, "_dinucleotide_shuffled_intergenic.fasta"))
  write_fasta_dt(shuffled[, .(shuffle_id, sequence = shuffle_sequence)], fasta_path)

  blast_summary <- data.table(n_primary_candidates = NA_integer_, n_primary_families = NA_integer_, n_filtered_edges = NA_integer_, n_within_edges = NA_integer_)
  primary_ids <- character()
  if (RUN_BLAST) {
    db_prefix <- file.path(BLAST_DIR, paste0(rep_tag, "_db"))
    blast_out <- file.path(BLAST_DIR, paste0(rep_tag, "_self_blast.tsv"))
    system2(makeblastdb, args = c("-in", shQuote(fasta_path), "-dbtype", "nucl", "-out", shQuote(db_prefix)), stdout = TRUE, stderr = TRUE)
    outfmt <- "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen"
    system2(blastn, args = c(
      "-task", BLAST_TASK,
      "-query", shQuote(fasta_path),
      "-db", shQuote(db_prefix),
      "-out", shQuote(blast_out),
      "-outfmt", shQuote(outfmt),
      "-evalue", as.character(BLAST_EVALUE),
      "-word_size", as.character(BLAST_WORD_SIZE),
      "-dust", BLAST_DUST,
      "-soft_masking", BLAST_SOFT_MASKING
    ), stdout = TRUE, stderr = TRUE)
    parsed <- parse_blast_and_count(blast_out, id_map)
    blast_summary <- parsed$summary
    primary_ids <- parsed$primary_ids
  }

  hp_summary <- data.table(n_permissive_hairpin_candidates = NA_integer_, n_stringent_hairpin_candidates = NA_integer_)
  if (length(primary_ids)) {
    primary_seqs <- shuffled[shuffle_id %in% primary_ids, .(shuffle_id, genome_id, intergenic_id, sequence = shuffle_sequence)]
    hp <- rbindlist(lapply(primary_seqs$sequence, function(x) as.data.table(scan_one_best_hairpin(x))), fill = TRUE)
    hp_summary <- data.table(
      n_permissive_hairpin_candidates = sum(hp$has_permissive, na.rm = TRUE),
      n_stringent_hairpin_candidates = sum(hp$has_stringent, na.rm = TRUE)
    )
  }

  all_rep_summaries[[rr]] <- cbind(data.table(replicate = rep_tag), blast_summary, hp_summary)
  if (!KEEP_FASTA && file.exists(fasta_path)) unlink(fasta_path)
}

null_summary <- rbindlist(all_rep_summaries, fill = TRUE)
shuffle_qc <- rbindlist(shuffle_qc_list, fill = TRUE)
write_table(null_summary, "dinucleotide_shuffle_null_replicate_summary.csv")
write_table(shuffle_qc, "dinucleotide_shuffle_qc_summary.csv")

# ---- Observed vs null calibration -------------------------------------------
layer_map <- data.table(
  layer = c("primary_recurrent_candidates", "permissive_hairpin_candidates", "stringent_hairpin_candidates"),
  null_column = c("n_primary_candidates", "n_permissive_hairpin_candidates", "n_stringent_hairpin_candidates")
)
calib <- merge(obs_counts, layer_map, by = "layer", all.y = TRUE)
calib[, null_mean := vapply(null_column, function(cc) mean(null_summary[[cc]], na.rm = TRUE), numeric(1))]
calib[, null_sd := vapply(null_column, function(cc) sd(null_summary[[cc]], na.rm = TRUE), numeric(1))]
calib[, null_median := vapply(null_column, function(cc) median(null_summary[[cc]], na.rm = TRUE), numeric(1))]
calib[, null_p95 := vapply(null_column, function(cc) as.numeric(quantile(null_summary[[cc]], 0.95, na.rm = TRUE)), numeric(1))]
calib[, enrichment_vs_null_mean := observed_count / null_mean]
calib[, z_score := (observed_count - null_mean) / null_sd]
calib[, empirical_p_upper := vapply(seq_len(.N), function(i) {
  cc <- null_column[i]
  obs <- observed_count[i]
  if (is.na(obs) || is.na(cc) || !cc %in% names(null_summary)) return(NA_real_)
  (sum(null_summary[[cc]] >= obs, na.rm = TRUE) + 1) / (sum(!is.na(null_summary[[cc]])) + 1)
}, numeric(1))]
calib[, empirical_fdr_proxy := pmin(1, null_mean / pmax(observed_count, 1))]
write_table(calib, "observed_vs_dinucleotide_null_calibration.csv")

report_lines <- c(
  "# Script 10A compositional null report",
  "",
  paste0("Generated: ", Sys.time()),
  paste0("Project directory: `", PROJECT_DIR, "`"),
  paste0("Replicates requested: ", N_REPS),
  paste0("BLAST run: ", RUN_BLAST),
  "",
  "## Potato addressed",
  "This script calibrates repeat and hairpin counts against exact dinucleotide-preserving shuffled intergenic controls. It does not use mock data.",
  "",
  "## Key outputs",
  "- `dinucleotide_shuffle_null_replicate_summary.csv`",
  "- `observed_vs_dinucleotide_null_calibration.csv`",
  "- `dinucleotide_shuffle_qc_summary.csv`",
  "",
  "## Claim boundary",
  "Use these outputs to say whether observed recurrence and hairpin-tier counts exceed high-GC compositional background. Do not claim function, folding, transcription termination, or recombination mechanism from this null model alone."
)
writeLines(report_lines, file.path(REPORT_DIR, "10a_compositional_null_report.md"))

message("Script 10A complete. Outputs: ", OUT_DIR)
