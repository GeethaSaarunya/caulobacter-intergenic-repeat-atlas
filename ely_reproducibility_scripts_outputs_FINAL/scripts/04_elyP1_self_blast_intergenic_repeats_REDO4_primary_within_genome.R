###############################################################################
# 04_elyP1_self_blast_intergenic_repeats.R
#
# Paper 1_thesis / Ely Caulobacter project
#
# Purpose:
#   Define BLAST-supported recurrent intergenic repeat candidates.
#
# REDO4 / Potato-safe revision:
#   - Script 03 defines ALL intergenic regions.
#   - Script 04 defines PRIMARY repeats only when an intergenic region has
#     within-genome recurrence by self-BLAST.
#   - Cross-genome-only matches are retained as conserved intergenic homologs
#     / sensitivity candidates, but they are NOT the primary repeat call.
#   - This prevents the main paper from overcalling conserved intergenic
#     homology as "repeats".
#
# Required external tools:
#   BLAST+ command-line tools: makeblastdb and blastn
#   This version searches ~/Desktop/ncbi-blast-2.16.0+/bin automatically.
#
# Main input:
#   outputs_elyP1_paper1_thesis/03_intergenic/intergenic_regions_all.csv
#
# Main outputs:
#   outputs_elyP1_paper1_thesis/04_intergenic_repeats/
#     - blast_raw_hits.tsv
#     - blast_raw_hits_parsed.csv
#     - blast_filtered_hits.tsv
#     - blast_filtered_best_pairs.tsv
#     - blast_primary_within_genome_best_pairs.tsv
#     - blast_cross_genome_best_pairs.tsv
#     - intergenic_repeat_candidates.csv
#         * PRIMARY downstream table: within-genome recurrent repeats only
#     - intergenic_repeat_candidates_primary.csv
#         * same as above, explicit filename
#     - intergenic_blast_supported_candidates_all.csv
#         * primary repeats + cross-genome-only homolog candidates
#     - intergenic_conserved_homologs_cross_genome_only.csv
#     - primary_repeat_family_members.csv
#     - primary_repeat_family_summary.csv
#     - primary_repeat_family_crossgenome_support.csv
#     - repeat_candidate_summary_by_genome.csv
#     - intergenic_regions_with_repeat_flags.csv
#     - primary_intergenic_repeat_candidate_sequences.fasta
#     - intergenic_repeat_candidate_sequences.fasta
#         * compatibility copy of the primary FASTA for Script 05
###############################################################################

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("Package 'data.table' is required. Install with install.packages('data.table').")
  }
})

library(data.table)

# -----------------------------------------------------------------------------
# 0. Working directory and project paths
# -----------------------------------------------------------------------------

setwd("~/Desktop/Ely")

PROJECT_ROOT <- getwd()
OUTPUT_ROOT <- file.path(PROJECT_ROOT, "outputs_elyP1_paper1_thesis")
INPUT_DIR_03 <- file.path(OUTPUT_ROOT, "03_intergenic")
OUTPUT_DIR <- file.path(OUTPUT_ROOT, "04_intergenic_repeats")
BLAST_DIR <- file.path(OUTPUT_DIR, "blast_work")
SEQ_BY_GENOME_DIR <- file.path(OUTPUT_DIR, "primary_repeat_candidate_sequences_by_genome")
LOG_DIR <- file.path(OUTPUT_ROOT, "logs")

for (d in c(OUTPUT_ROOT, OUTPUT_DIR, BLAST_DIR, SEQ_BY_GENOME_DIR, LOG_DIR)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

SCRIPT_NAME <- "04_elyP1_self_blast_intergenic_repeats.R"
SCRIPT_VERSION <- "REDO4_primary_within_genome_repeats"
RUN_START <- Sys.time()

# -----------------------------------------------------------------------------
# 1. User-tunable parameters
# -----------------------------------------------------------------------------

as_int_env <- function(name, default) {
  x <- Sys.getenv(name, unset = NA_character_)
  if (is.na(x) || !nzchar(x)) return(as.integer(default))
  as.integer(x)
}

as_num_env <- function(name, default) {
  x <- Sys.getenv(name, unset = NA_character_)
  if (is.na(x) || !nzchar(x)) return(as.numeric(default))
  as.numeric(x)
}

as_chr_env <- function(name, default) {
  x <- Sys.getenv(name, unset = NA_character_)
  if (is.na(x) || !nzchar(x)) return(default)
  x
}

as_bool_env <- function(name, default = FALSE) {
  x <- Sys.getenv(name, unset = NA_character_)
  if (is.na(x) || !nzchar(x)) return(isTRUE(default))
  tolower(x) %in% c("true", "t", "1", "yes", "y")
}

normalize_existing_or_possible_path <- function(x) {
  if (is.na(x) || !nzchar(x)) return(NA_character_)
  path.expand(x)
}

get_candidate_blast_dirs <- function() {
  env_dirs <- c(
    Sys.getenv("ELYP1_BLAST_BIN_DIR", unset = ""),
    Sys.getenv("ELYP1_BLAST_DIR", unset = ""),
    Sys.getenv("BLAST_HOME", unset = ""),
    Sys.getenv("NCBI_BLAST_HOME", unset = "")
  )

  common_dirs <- c(
    "~/Desktop/ncbi-blast-2.16.0+",
    "~/Desktop/ncbi-blast-2.16.0+/bin",
    "~/desktop/ncbi-blast-2.16.0+",
    "~/desktop/ncbi-blast-2.16.0+/bin",
    file.path(PROJECT_ROOT, "ncbi-blast-2.16.0+"),
    file.path(PROJECT_ROOT, "ncbi-blast-2.16.0+", "bin")
  )

  base_dirs <- unique(vapply(c(env_dirs, common_dirs), normalize_existing_or_possible_path, character(1)))
  base_dirs <- base_dirs[!is.na(base_dirs) & nzchar(base_dirs)]
  expanded <- unique(c(base_dirs, file.path(base_dirs, "bin")))
  expanded[dir.exists(expanded)]
}

resolve_blast_executable <- function(tool) {
  from_path <- Sys.which(tool)
  if (nzchar(from_path)) return(normalizePath(from_path, mustWork = FALSE))

  exe <- if (.Platform$OS.type == "windows") paste0(tool, ".exe") else tool
  dirs <- get_candidate_blast_dirs()
  candidates <- file.path(dirs, exe)
  hits <- candidates[file.exists(candidates)]
  if (length(hits) > 0L) return(normalizePath(hits[1], mustWork = FALSE))
  ""
}

PARALLEL_CORES <- max(1L, as_int_env("ELYP1_CORES", parallel::detectCores(logical = FALSE)))
MIN_ALIGN_BP <- as_int_env("ELYP1_REPEAT_MIN_ALIGN_BP", 25L)
MIN_PIDENT <- as_num_env("ELYP1_REPEAT_MIN_PIDENT", 80)
MAX_EVALUE <- as_num_env("ELYP1_REPEAT_MAX_EVALUE", 1e-4)
MIN_ONE_SIDE_COV <- as_num_env("ELYP1_REPEAT_MIN_ONE_SIDE_COV", 0)
MAX_TARGET_SEQS <- as_int_env("ELYP1_BLAST_MAX_TARGET_SEQS", 5000L)
MAX_HSPS <- as_int_env("ELYP1_BLAST_MAX_HSPS", 10L)
BLAST_TASK <- as_chr_env("ELYP1_BLAST_TASK", "blastn-short")
BLAST_DUST <- as_chr_env("ELYP1_BLAST_DUST", "yes")
FORCE_BLAST <- as_bool_env("ELYP1_FORCE_BLAST", TRUE)
WRITE_DUCKDB <- as_bool_env("ELYP1_WRITE_DUCKDB", TRUE)

# Potato-safe biological switch:
#   TRUE  = primary repeat candidates must have at least one within-genome BLAST partner.
#   FALSE = broad/sensitivity behavior; not recommended for Paper 1 main claim.
PRIMARY_REQUIRES_WITHIN_GENOME <- as_bool_env("ELYP1_PRIMARY_REQUIRES_WITHIN_GENOME", TRUE)

# Optional stricter primary filters. These are applied after broad BLAST filtering.
# Defaults are identical to the broad BLAST filter, but can be tightened without
# rerunning the whole script design.
PRIMARY_MIN_ALIGN_BP <- as_int_env("ELYP1_PRIMARY_REPEAT_MIN_ALIGN_BP", MIN_ALIGN_BP)
PRIMARY_MIN_PIDENT <- as_num_env("ELYP1_PRIMARY_REPEAT_MIN_PIDENT", MIN_PIDENT)
PRIMARY_MAX_EVALUE <- as_num_env("ELYP1_PRIMARY_REPEAT_MAX_EVALUE", MAX_EVALUE)

# -----------------------------------------------------------------------------
# 2. Helper functions
# -----------------------------------------------------------------------------

pick_col <- function(dt, candidates, required = TRUE, label = "column") {
  hit <- intersect(candidates, names(dt))
  if (length(hit) > 0L) return(hit[1])
  if (required) stop("Could not find required ", label, ". Tried: ", paste(candidates, collapse = ", "))
  NA_character_
}

sanitize_id <- function(x) {
  x <- as.character(x)
  x <- gsub("[^A-Za-z0-9_.:-]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  x
}

wrap_sequence <- function(seq, width = 80L) {
  seq <- as.character(seq)
  if (!nzchar(seq)) return("")
  starts <- seq(1L, nchar(seq), by = width)
  paste(substring(seq, starts, pmin(starts + width - 1L, nchar(seq))), collapse = "\n")
}

write_fasta_dt <- function(dt, id_col, seq_col, file, header_cols = NULL) {
  con <- file(file, open = "wt")
  on.exit(close(con), add = TRUE)
  if (nrow(dt) == 0L) return(invisible(file))
  for (i in seq_len(nrow(dt))) {
    id <- as.character(dt[[id_col]][i])
    extra <- ""
    if (!is.null(header_cols)) {
      existing <- intersect(header_cols, names(dt))
      if (length(existing) > 0L) {
        vals <- vapply(existing, function(cc) paste0(cc, "=", as.character(dt[[cc]][i])), character(1))
        extra <- paste0(" ", paste(vals, collapse = ";"))
      }
    }
    writeLines(paste0(">", id, extra), con)
    writeLines(wrap_sequence(dt[[seq_col]][i]), con)
  }
  invisible(file)
}

safe_file_size <- function(path) {
  if (!file.exists(path)) return(0)
  as.numeric(file.info(path)$size)
}

run_cmd <- function(cmd, args, log_file) {
  out <- tryCatch({
    res <- system2(cmd, args = args, stdout = TRUE, stderr = TRUE)
    status <- attr(res, "status")
    if (is.null(status)) status <- 0L
    list(status = as.integer(status), output = res)
  }, error = function(e) {
    list(status = 999L, output = conditionMessage(e))
  })
  writeLines(c(
    paste0("Command: ", cmd, " ", paste(args, collapse = " ")),
    paste0("Status: ", out$status),
    "Output:",
    as.character(out$output),
    ""
  ), con = log_file, sep = "\n", useBytes = TRUE)
  out
}

make_pair_id <- function(a, b) {
  aa <- pmin(a, b)
  bb <- pmax(a, b)
  paste(aa, bb, sep = "||")
}

make_components <- function(edges, family_prefix = "RF") {
  if (nrow(edges) == 0L) {
    return(data.table(blast_id = character(), component_root = character(), family_id = character()))
  }

  nodes <- sort(unique(c(edges$qseqid, edges$sseqid)))
  parent <- setNames(nodes, nodes)

  find_root <- function(x) {
    while (!identical(parent[[x]], x)) {
      parent[[x]] <<- parent[[parent[[x]]]]
      x <- parent[[x]]
    }
    x
  }

  union_nodes <- function(a, b) {
    ra <- find_root(a)
    rb <- find_root(b)
    if (!identical(ra, rb)) {
      if (ra < rb) parent[[rb]] <<- ra else parent[[ra]] <<- rb
    }
  }

  for (i in seq_len(nrow(edges))) union_nodes(edges$qseqid[i], edges$sseqid[i])

  roots <- vapply(nodes, find_root, character(1))
  comp <- data.table(blast_id = nodes, component_root = roots)
  comp[, family_index := .GRP, by = component_root]
  comp[, family_id := sprintf("%s%05d", family_prefix, family_index)]
  comp[, family_index := NULL]
  comp[]
}

safe_count <- function(x) as.integer(sum(x, na.rm = TRUE))

# -----------------------------------------------------------------------------
# 3. Input loading
# -----------------------------------------------------------------------------

input_intergenic_csv <- file.path(INPUT_DIR_03, "intergenic_regions_all.csv")
if (!file.exists(input_intergenic_csv)) {
  stop("Missing Script 03 output: ", input_intergenic_csv,
       "\nRun 03_elyP1_define_intergenic_regions.R before Script 04.")
}

message("Reading Script 03 intergenic regions: ", input_intergenic_csv)
intergenic_all <- fread(input_intergenic_csv)
if (nrow(intergenic_all) == 0L) stop("intergenic_regions_all.csv is empty. Cannot run self-BLAST.")

genome_col <- pick_col(intergenic_all, c("genome_id", "genome", "strain"), label = "genome ID column")
seq_col <- pick_col(intergenic_all, c("sequence", "intergenic_sequence", "seq"), label = "sequence column")
id_col <- pick_col(intergenic_all, c("intergenic_id", "region_id", "id"), required = FALSE, label = "intergenic ID column")
length_col <- pick_col(intergenic_all, c("intergenic_length_bp", "length_bp", "length", "width"), required = FALSE, label = "length column")
start_col <- pick_col(intergenic_all, c("intergenic_start", "start", "start_bp", "region_start"), required = FALSE, label = "start column")
end_col <- pick_col(intergenic_all, c("intergenic_end", "end", "end_bp", "region_end"), required = FALSE, label = "end column")

setnames(intergenic_all, genome_col, "genome_id")
setnames(intergenic_all, seq_col, "sequence")
if (!is.na(id_col) && id_col != "intergenic_id") setnames(intergenic_all, id_col, "intergenic_id")
if (is.na(id_col)) intergenic_all[, intergenic_id := sprintf("IG%05d", seq_len(.N)), by = genome_id]
if (!is.na(length_col) && length_col != "intergenic_length_bp") setnames(intergenic_all, length_col, "intergenic_length_bp")
if (is.na(length_col)) intergenic_all[, intergenic_length_bp := nchar(sequence)]
if (!is.na(start_col) && start_col != "intergenic_start") setnames(intergenic_all, start_col, "intergenic_start")
if (!is.na(end_col) && end_col != "intergenic_end") setnames(intergenic_all, end_col, "intergenic_end")

intergenic_all[, sequence := toupper(gsub("\\s+", "", as.character(sequence)))]
intergenic_all[, intergenic_length_bp := as.integer(ifelse(is.na(intergenic_length_bp), nchar(sequence), intergenic_length_bp))]
intergenic_all[, observed_sequence_length_bp := as.integer(nchar(sequence))]
intergenic_all[, sequence_length_match := intergenic_length_bp == observed_sequence_length_bp]
intergenic_all[, has_non_acgtn := grepl("[^ACGTN]", sequence)]

intergenic_all[, blast_id_base := sanitize_id(paste(genome_id, intergenic_id, sep = "__"))]
intergenic_all[, blast_id := make.unique(blast_id_base, sep = "_")]
intergenic_all[, blast_id_base := NULL]

blast_eligible <- intergenic_all[
  !is.na(sequence) & nzchar(sequence) &
    observed_sequence_length_bp >= MIN_ALIGN_BP &
    !has_non_acgtn &
    sequence_length_match == TRUE
]

if (nrow(blast_eligible) == 0L) stop("No BLAST-eligible intergenic sequences after length/sequence QC filters.")

message("Total intergenic regions: ", nrow(intergenic_all))
message("BLAST-eligible intergenic regions: ", nrow(blast_eligible))

id_map_cols <- intersect(c(
  "blast_id", "genome_id", "intergenic_id", "intergenic_start", "intergenic_end",
  "intergenic_length_bp", "observed_sequence_length_bp", "upstream_locus_tag",
  "downstream_locus_tag", "upstream_product", "downstream_product", "orientation_class"
), names(intergenic_all))

blast_id_map <- intergenic_all[, ..id_map_cols]
fwrite(blast_id_map, file.path(OUTPUT_DIR, "intergenic_blast_id_map.csv"))

blast_fasta <- file.path(BLAST_DIR, "intergenic_sequences_for_self_blast.fasta")
write_fasta_dt(
  blast_eligible,
  id_col = "blast_id",
  seq_col = "sequence",
  file = blast_fasta,
  header_cols = intersect(c("genome_id", "intergenic_id", "intergenic_start", "intergenic_end", "intergenic_length_bp"), names(blast_eligible))
)
file.copy(blast_fasta, file.path(OUTPUT_DIR, "intergenic_sequences_for_self_blast.fasta"), overwrite = TRUE)

# -----------------------------------------------------------------------------
# 4. Run BLAST self-search
# -----------------------------------------------------------------------------

makeblastdb_bin <- resolve_blast_executable("makeblastdb")
blastn_bin <- resolve_blast_executable("blastn")
blast_search_dirs <- get_candidate_blast_dirs()

message("Resolved makeblastdb: ", ifelse(nzchar(makeblastdb_bin), makeblastdb_bin, "NOT FOUND"))
message("Resolved blastn: ", ifelse(nzchar(blastn_bin), blastn_bin, "NOT FOUND"))

blast_raw_tsv <- file.path(OUTPUT_DIR, "blast_raw_hits.tsv")
blast_db_prefix <- file.path(BLAST_DIR, "intergenic_self_db")
blast_log <- file.path(LOG_DIR, "04_self_blast_commands.log")

blast_available <- nzchar(makeblastdb_bin) && nzchar(blastn_bin)

blast_run_status <- data.table(
  script = SCRIPT_NAME,
  script_version = SCRIPT_VERSION,
  run_start = as.character(RUN_START),
  makeblastdb_path = makeblastdb_bin,
  blastn_path = blastn_bin,
  blast_search_dirs = paste(blast_search_dirs, collapse = ";"),
  blast_available = blast_available,
  force_blast = FORCE_BLAST,
  blast_task = BLAST_TASK,
  blast_dust = BLAST_DUST,
  cores = PARALLEL_CORES,
  min_align_bp = MIN_ALIGN_BP,
  min_pident = MIN_PIDENT,
  max_evalue = MAX_EVALUE,
  min_one_side_cov = MIN_ONE_SIDE_COV,
  primary_requires_within_genome = PRIMARY_REQUIRES_WITHIN_GENOME,
  primary_min_align_bp = PRIMARY_MIN_ALIGN_BP,
  primary_min_pident = PRIMARY_MIN_PIDENT,
  primary_max_evalue = PRIMARY_MAX_EVALUE,
  max_target_seqs = MAX_TARGET_SEQS,
  max_hsps = MAX_HSPS
)

if (!blast_available) {
  fwrite(blast_run_status, file.path(OUTPUT_DIR, "blast_run_config.csv"))
  report_file <- file.path(OUTPUT_DIR, "04_self_blast_repeat_report.md")
  writeLines(c(
    "# Script 04 self-BLAST repeat report",
    "",
    "## Status",
    "BLAST+ command-line tools were not found on PATH or in the configured local folders.",
    "",
    "This script automatically checks ~/Desktop/ncbi-blast-2.16.0+ and its bin/ folder.",
    "If your BLAST+ folder is somewhere else, set one of these before running:",
    "",
    "```r",
    "Sys.setenv(ELYP1_BLAST_DIR = \"~/Desktop/ncbi-blast-2.16.0+\")",
    "# or",
    "Sys.setenv(ELYP1_BLAST_BIN_DIR = \"~/Desktop/ncbi-blast-2.16.0+/bin\")",
    "```",
    "",
    "## Potato-mode boundary",
    "No repeat candidates were defined because self-BLAST could not be run."
  ), report_file)
  stop("BLAST+ tools not found. Need both makeblastdb and blastn on PATH or in ELYP1_BLAST_DIR/ELYP1_BLAST_BIN_DIR. Tried: ",
       paste(blast_search_dirs, collapse = "; "))
}

if (FORCE_BLAST || !file.exists(blast_raw_tsv) || safe_file_size(blast_raw_tsv) == 0) {
  if (file.exists(blast_log)) file.remove(blast_log)

  message("Running makeblastdb...")
  makeblastdb_args <- c(
    "-in", shQuote(blast_fasta),
    "-dbtype", "nucl",
    "-parse_seqids",
    "-out", shQuote(blast_db_prefix)
  )
  mk <- run_cmd(makeblastdb_bin, makeblastdb_args, blast_log)
  if (mk$status != 0L) stop("makeblastdb failed. See log: ", blast_log)

  outfmt <- paste("6", "qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen")

  message("Running blastn self-search...")
  blast_args <- c(
    "-query", shQuote(blast_fasta),
    "-db", shQuote(blast_db_prefix),
    "-task", BLAST_TASK,
    "-dust", BLAST_DUST,
    "-outfmt", shQuote(outfmt),
    "-evalue", as.character(MAX_EVALUE),
    "-perc_identity", as.character(MIN_PIDENT),
    "-num_threads", as.character(PARALLEL_CORES),
    "-max_target_seqs", as.character(MAX_TARGET_SEQS),
    "-max_hsps", as.character(MAX_HSPS),
    "-out", shQuote(blast_raw_tsv)
  )
  bl <- run_cmd(blastn_bin, blast_args, blast_log)
  if (bl$status != 0L) stop("blastn failed. See log: ", blast_log)
} else {
  message("Using existing BLAST output: ", blast_raw_tsv)
}

blast_run_status[, blast_raw_tsv := blast_raw_tsv]
blast_run_status[, blast_raw_size_bytes := safe_file_size(blast_raw_tsv)]
fwrite(blast_run_status, file.path(OUTPUT_DIR, "blast_run_config.csv"))

# -----------------------------------------------------------------------------
# 5. Parse and filter BLAST hits
# -----------------------------------------------------------------------------

blast_cols <- c(
  "qseqid", "sseqid", "pident", "align_bp", "mismatch", "gapopen",
  "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qlen", "slen"
)

if (!file.exists(blast_raw_tsv) || safe_file_size(blast_raw_tsv) == 0) {
  blast_raw <- data.table()
} else {
  blast_raw <- fread(blast_raw_tsv, header = FALSE, sep = "\t", col.names = blast_cols)
}

if (nrow(blast_raw) > 0L) {
  num_cols <- setdiff(blast_cols, c("qseqid", "sseqid"))
  blast_raw[, (num_cols) := lapply(.SD, as.numeric), .SDcols = num_cols]
  blast_raw[, qcov_align := as.numeric(align_bp / qlen)]
  blast_raw[, scov_align := as.numeric(align_bp / slen)]
  blast_raw[, max_one_side_cov := pmax(qcov_align, scov_align, na.rm = TRUE)]
  blast_raw[, reciprocal_or_self_id := qseqid == sseqid]

  meta_cols <- intersect(c("blast_id", "genome_id", "intergenic_id", "intergenic_start", "intergenic_end", "intergenic_length_bp"), names(intergenic_all))
  meta <- unique(intergenic_all[, ..meta_cols])

  qmeta <- copy(meta)
  setnames(qmeta, names(qmeta), paste0("q_", names(qmeta)))
  setnames(qmeta, "q_blast_id", "qseqid")

  smeta <- copy(meta)
  setnames(smeta, names(smeta), paste0("s_", names(smeta)))
  setnames(smeta, "s_blast_id", "sseqid")

  blast_raw <- merge(blast_raw, qmeta, by = "qseqid", all.x = TRUE)
  blast_raw <- merge(blast_raw, smeta, by = "sseqid", all.x = TRUE)

  blast_raw[, hit_scope := fifelse(q_genome_id == s_genome_id, "within_genome", "cross_genome")]
  blast_raw[, pair_id := make_pair_id(qseqid, sseqid)]

  blast_filtered <- blast_raw[
    qseqid != sseqid &
      !is.na(sseqid) & !is.na(qseqid) &
      align_bp >= MIN_ALIGN_BP &
      pident >= MIN_PIDENT &
      evalue <= MAX_EVALUE &
      max_one_side_cov >= MIN_ONE_SIDE_COV
  ]

  setorder(blast_filtered, pair_id, -bitscore, -align_bp, evalue, -pident)
  blast_best_pairs <- blast_filtered[, .SD[1], by = pair_id]

  primary_within_pairs <- blast_best_pairs[
    hit_scope == "within_genome" &
      align_bp >= PRIMARY_MIN_ALIGN_BP &
      pident >= PRIMARY_MIN_PIDENT &
      evalue <= PRIMARY_MAX_EVALUE
  ]

  cross_genome_pairs <- blast_best_pairs[hit_scope == "cross_genome"]

} else {
  blast_filtered <- data.table()
  blast_best_pairs <- data.table()
  primary_within_pairs <- data.table()
  cross_genome_pairs <- data.table()
}

fwrite(blast_raw, file.path(OUTPUT_DIR, "blast_raw_hits_parsed.csv"))
fwrite(blast_filtered, file.path(OUTPUT_DIR, "blast_filtered_hits.tsv"), sep = "\t")
fwrite(blast_best_pairs, file.path(OUTPUT_DIR, "blast_filtered_best_pairs.tsv"), sep = "\t")
fwrite(primary_within_pairs, file.path(OUTPUT_DIR, "blast_primary_within_genome_best_pairs.tsv"), sep = "\t")
fwrite(cross_genome_pairs, file.path(OUTPUT_DIR, "blast_cross_genome_best_pairs.tsv"), sep = "\t")

# -----------------------------------------------------------------------------
# 6. Define primary repeats, cross-only homologs, and candidate-level statistics
# -----------------------------------------------------------------------------

if (nrow(blast_best_pairs) > 0L) {
  edge_long_all <- rbindlist(list(
    blast_best_pairs[, .(blast_id = qseqid, partner_blast_id = sseqid, partner_genome_id = s_genome_id,
                         hit_scope, align_bp, pident, evalue, bitscore, pair_id)],
    blast_best_pairs[, .(blast_id = sseqid, partner_blast_id = qseqid, partner_genome_id = q_genome_id,
                         hit_scope, align_bp, pident, evalue, bitscore, pair_id)]
  ), use.names = TRUE, fill = TRUE)

  candidate_stats_all <- edge_long_all[, .(
    n_blast_partner_regions = as.integer(uniqueN(partner_blast_id)),
    n_blast_partner_genomes = as.integer(uniqueN(partner_genome_id)),
    n_within_genome_pairs = as.integer(uniqueN(pair_id[hit_scope == "within_genome"])),
    n_cross_genome_pairs = as.integer(uniqueN(pair_id[hit_scope == "cross_genome"])),
    n_cross_genome_partner_genomes = as.integer(uniqueN(partner_genome_id[hit_scope == "cross_genome"])),
    best_align_bp = as.numeric(max(as.numeric(align_bp), na.rm = TRUE)),
    best_pident = as.numeric(max(as.numeric(pident), na.rm = TRUE)),
    best_bitscore = as.numeric(max(as.numeric(bitscore), na.rm = TRUE)),
    best_evalue = as.numeric(min(as.numeric(evalue), na.rm = TRUE))
  ), by = blast_id]

  all_blast_nodes <- candidate_stats_all$blast_id
  primary_repeat_nodes <- unique(c(primary_within_pairs$qseqid, primary_within_pairs$sseqid))
  cross_only_nodes <- setdiff(all_blast_nodes, primary_repeat_nodes)

  all_candidates <- merge(intergenic_all[blast_id %in% all_blast_nodes], candidate_stats_all, by = "blast_id", all.x = TRUE)
  all_candidates[, blast_supported_candidate := TRUE]
  all_candidates[, primary_repeat_candidate := blast_id %in% primary_repeat_nodes]
  all_candidates[, cross_genome_only_homolog_candidate := blast_id %in% cross_only_nodes & n_cross_genome_pairs > 0 & n_within_genome_pairs == 0]
  all_candidates[, repeat_support_class := fifelse(
    primary_repeat_candidate & n_cross_genome_pairs > 0,
    "primary_within_genome_repeat_with_cross_genome_support",
    fifelse(primary_repeat_candidate,
            "primary_within_genome_repeat_only",
            "cross_genome_only_conserved_intergenic_homolog")
  )]

  primary_repeat_candidates <- all_candidates[primary_repeat_candidate == TRUE]
  cross_only_homologs <- all_candidates[cross_genome_only_homolog_candidate == TRUE]

} else {
  candidate_stats_all <- data.table()
  all_candidates <- data.table()
  primary_repeat_candidates <- data.table()
  cross_only_homologs <- data.table()
}

# -----------------------------------------------------------------------------
# 7. Primary repeat families from within-genome edges only
# -----------------------------------------------------------------------------

if (nrow(primary_within_pairs) > 0L) {
  primary_components <- make_components(primary_within_pairs[, .(qseqid, sseqid)], family_prefix = "PRF")
  setnames(primary_components, "family_id", "primary_repeat_family_id")

  primary_family_members <- merge(primary_components, intergenic_all, by = "blast_id", all.x = TRUE)
  primary_family_members <- merge(
    primary_family_members,
    primary_repeat_candidates[, intersect(c(
      "blast_id", "repeat_support_class", "n_blast_partner_regions", "n_blast_partner_genomes",
      "n_within_genome_pairs", "n_cross_genome_pairs", "n_cross_genome_partner_genomes",
      "best_align_bp", "best_pident", "best_bitscore", "best_evalue"
    ), names(primary_repeat_candidates)), with = FALSE],
    by = "blast_id",
    all.x = TRUE
  )

  primary_family_summary <- primary_family_members[, .(
    genome_id = paste(sort(unique(genome_id)), collapse = ";"),
    n_members = as.integer(.N),
    n_unique_genomes_inside_family = as.integer(uniqueN(genome_id)),
    median_intergenic_length_bp = as.numeric(median(as.numeric(intergenic_length_bp), na.rm = TRUE)),
    min_intergenic_length_bp = as.numeric(min(as.numeric(intergenic_length_bp), na.rm = TRUE)),
    max_intergenic_length_bp = as.numeric(max(as.numeric(intergenic_length_bp), na.rm = TRUE)),
    n_members_with_cross_genome_support = as.integer(sum(n_cross_genome_pairs > 0, na.rm = TRUE)),
    max_cross_genome_partner_genomes = as.integer(max(n_cross_genome_partner_genomes, na.rm = TRUE))
  ), by = primary_repeat_family_id]

  primary_family_summary[, family_scope := fifelse(
    n_members_with_cross_genome_support > 0,
    "within_genome_repeat_family_with_cross_genome_support",
    "within_genome_repeat_family_only"
  )]

  # Cross-genome support for primary repeat families.
  if (nrow(cross_genome_pairs) > 0L) {
    primary_member_map <- primary_family_members[, .(blast_id, primary_repeat_family_id, genome_id)]
    cross_long <- rbindlist(list(
      cross_genome_pairs[, .(blast_id = qseqid, partner_blast_id = sseqid, partner_genome_id = s_genome_id,
                             align_bp, pident, evalue, bitscore, pair_id)],
      cross_genome_pairs[, .(blast_id = sseqid, partner_blast_id = qseqid, partner_genome_id = q_genome_id,
                             align_bp, pident, evalue, bitscore, pair_id)]
    ), use.names = TRUE, fill = TRUE)

    primary_cross_support <- merge(cross_long, primary_member_map, by = "blast_id", all = FALSE)
    primary_repeat_family_crossgenome_support <- primary_cross_support[, .(
      n_cross_genome_best_pairs_touching_family = as.integer(uniqueN(pair_id)),
      n_primary_members_with_cross_support = as.integer(uniqueN(blast_id)),
      n_cross_partner_regions = as.integer(uniqueN(partner_blast_id)),
      n_cross_partner_genomes = as.integer(uniqueN(partner_genome_id)),
      cross_partner_genomes = paste(sort(unique(partner_genome_id)), collapse = ";"),
      best_cross_align_bp = as.numeric(max(as.numeric(align_bp), na.rm = TRUE)),
      best_cross_pident = as.numeric(max(as.numeric(pident), na.rm = TRUE)),
      best_cross_bitscore = as.numeric(max(as.numeric(bitscore), na.rm = TRUE)),
      best_cross_evalue = as.numeric(min(as.numeric(evalue), na.rm = TRUE))
    ), by = primary_repeat_family_id]
  } else {
    primary_repeat_family_crossgenome_support <- data.table()
  }

  if (nrow(primary_repeat_family_crossgenome_support) > 0L) {
    primary_family_summary <- merge(primary_family_summary, primary_repeat_family_crossgenome_support, by = "primary_repeat_family_id", all.x = TRUE)
  }

  # Fill numeric NA support columns after left join.
  support_fill_cols <- intersect(c(
    "n_cross_genome_best_pairs_touching_family", "n_primary_members_with_cross_support",
    "n_cross_partner_regions", "n_cross_partner_genomes", "best_cross_align_bp",
    "best_cross_pident", "best_cross_bitscore", "best_cross_evalue"
  ), names(primary_family_summary))
  for (cc in support_fill_cols) {
    idx <- which(is.na(primary_family_summary[[cc]]))
    if (length(idx) > 0L) set(primary_family_summary, i = idx, j = cc, value = 0)
  }
  if ("cross_partner_genomes" %in% names(primary_family_summary)) {
    idx <- which(is.na(primary_family_summary$cross_partner_genomes))
    if (length(idx) > 0L) set(primary_family_summary, i = idx, j = "cross_partner_genomes", value = "")
  }

  setorder(primary_family_summary, -n_members_with_cross_genome_support, -n_members, primary_repeat_family_id)

  primary_repeat_candidates <- merge(
    primary_repeat_candidates,
    primary_family_members[, .(blast_id, primary_repeat_family_id)],
    by = "blast_id",
    all.x = TRUE
  )

} else {
  primary_family_members <- data.table()
  primary_family_summary <- data.table()
  primary_repeat_family_crossgenome_support <- data.table()
}

# -----------------------------------------------------------------------------
# 8. Exploratory cross-genome-only homolog clusters
# -----------------------------------------------------------------------------

if (nrow(cross_genome_pairs) > 0L) {
  cross_components <- make_components(cross_genome_pairs[, .(qseqid, sseqid)], family_prefix = "XH")
  setnames(cross_components, "family_id", "cross_homolog_cluster_id")
  cross_homolog_cluster_members <- merge(cross_components, all_candidates, by = "blast_id", all.x = TRUE)
  cross_homolog_cluster_summary <- cross_homolog_cluster_members[, .(
    n_members = as.integer(.N),
    n_primary_repeat_members = as.integer(sum(primary_repeat_candidate == TRUE, na.rm = TRUE)),
    n_cross_only_members = as.integer(sum(cross_genome_only_homolog_candidate == TRUE, na.rm = TRUE)),
    n_genomes_present = as.integer(uniqueN(genome_id)),
    genomes_present = paste(sort(unique(genome_id)), collapse = ";"),
    median_intergenic_length_bp = as.numeric(median(as.numeric(intergenic_length_bp), na.rm = TRUE)),
    max_intergenic_length_bp = as.numeric(max(as.numeric(intergenic_length_bp), na.rm = TRUE))
  ), by = cross_homolog_cluster_id]
  cross_homolog_cluster_summary[, cluster_interpretation := "exploratory_cross_genome_homology_not_primary_repeat_family"]
  setorder(cross_homolog_cluster_summary, -n_genomes_present, -n_members, cross_homolog_cluster_id)
} else {
  cross_homolog_cluster_members <- data.table()
  cross_homolog_cluster_summary <- data.table()
}

# -----------------------------------------------------------------------------
# 9. Summaries and sequence outputs
# -----------------------------------------------------------------------------

denominator <- intergenic_all[, .(
  n_intergenic_regions = as.integer(.N),
  intergenic_bp_total = as.numeric(sum(as.numeric(intergenic_length_bp), na.rm = TRUE))
), by = genome_id]

if (nrow(all_candidates) > 0L) {
  all_summary <- all_candidates[, .(
    n_blast_supported_candidates_all = as.integer(.N),
    blast_supported_candidate_bp_total = as.numeric(sum(as.numeric(intergenic_length_bp), na.rm = TRUE)),
    n_primary_repeat_candidates = as.integer(sum(primary_repeat_candidate == TRUE, na.rm = TRUE)),
    primary_repeat_candidate_bp_total = as.numeric(sum(as.numeric(intergenic_length_bp[primary_repeat_candidate == TRUE]), na.rm = TRUE)),
    n_primary_repeat_only = as.integer(sum(repeat_support_class == "primary_within_genome_repeat_only", na.rm = TRUE)),
    n_primary_repeat_with_cross_support = as.integer(sum(repeat_support_class == "primary_within_genome_repeat_with_cross_genome_support", na.rm = TRUE)),
    n_cross_genome_only_homolog_candidates = as.integer(sum(cross_genome_only_homolog_candidate == TRUE, na.rm = TRUE)),
    cross_genome_only_homolog_bp_total = as.numeric(sum(as.numeric(intergenic_length_bp[cross_genome_only_homolog_candidate == TRUE]), na.rm = TRUE)),
    median_primary_repeat_length_bp = as.numeric(median(as.numeric(intergenic_length_bp[primary_repeat_candidate == TRUE]), na.rm = TRUE))
  ), by = genome_id]
} else {
  all_summary <- data.table(genome_id = character())
}

repeat_candidate_summary_by_genome <- merge(denominator, all_summary, by = "genome_id", all.x = TRUE)
num_fill_cols <- setdiff(names(repeat_candidate_summary_by_genome), "genome_id")
for (cc in num_fill_cols) {
  idx <- which(is.na(repeat_candidate_summary_by_genome[[cc]]))
  if (length(idx) > 0L) set(repeat_candidate_summary_by_genome, i = idx, j = cc, value = 0)
}

repeat_candidate_summary_by_genome[, pct_intergenic_regions_primary_repeat_candidate :=
                                     as.numeric(n_primary_repeat_candidates / n_intergenic_regions)]
repeat_candidate_summary_by_genome[, pct_intergenic_bp_primary_repeat_candidate :=
                                     as.numeric(primary_repeat_candidate_bp_total / intergenic_bp_total)]
repeat_candidate_summary_by_genome[, pct_intergenic_regions_cross_only_homolog_candidate :=
                                     as.numeric(n_cross_genome_only_homolog_candidates / n_intergenic_regions)]
repeat_candidate_summary_by_genome[, pct_intergenic_regions_blast_supported_all :=
                                     as.numeric(n_blast_supported_candidates_all / n_intergenic_regions)]

# FASTA outputs.
write_fasta_dt(
  primary_repeat_candidates,
  id_col = "blast_id",
  seq_col = "sequence",
  file = file.path(OUTPUT_DIR, "primary_intergenic_repeat_candidate_sequences.fasta"),
  header_cols = intersect(c("genome_id", "intergenic_id", "primary_repeat_family_id", "repeat_support_class", "intergenic_length_bp"), names(primary_repeat_candidates))
)

# Compatibility name for downstream Script 05. This is now PRIMARY repeats only.
file.copy(
  file.path(OUTPUT_DIR, "primary_intergenic_repeat_candidate_sequences.fasta"),
  file.path(OUTPUT_DIR, "intergenic_repeat_candidate_sequences.fasta"),
  overwrite = TRUE
)

write_fasta_dt(
  all_candidates,
  id_col = "blast_id",
  seq_col = "sequence",
  file = file.path(OUTPUT_DIR, "all_blast_supported_intergenic_candidate_sequences.fasta"),
  header_cols = intersect(c("genome_id", "intergenic_id", "repeat_support_class", "intergenic_length_bp"), names(all_candidates))
)

write_fasta_dt(
  cross_only_homologs,
  id_col = "blast_id",
  seq_col = "sequence",
  file = file.path(OUTPUT_DIR, "cross_genome_only_conserved_homolog_sequences.fasta"),
  header_cols = intersect(c("genome_id", "intergenic_id", "repeat_support_class", "intergenic_length_bp"), names(cross_only_homologs))
)

if (nrow(primary_repeat_candidates) > 0L) {
  for (gg in sort(unique(primary_repeat_candidates$genome_id))) {
    sub <- primary_repeat_candidates[genome_id == gg]
    write_fasta_dt(
      sub,
      id_col = "blast_id",
      seq_col = "sequence",
      file = file.path(SEQ_BY_GENOME_DIR, paste0(gg, "_primary_repeat_candidates.fasta")),
      header_cols = intersect(c("genome_id", "intergenic_id", "primary_repeat_family_id", "repeat_support_class", "intergenic_length_bp"), names(sub))
    )
  }
}

# Write tables. For backward compatibility, intergenic_repeat_candidates.csv is
# the primary table, not the broad all-candidate table.
fwrite(primary_repeat_candidates, file.path(OUTPUT_DIR, "intergenic_repeat_candidates.csv"))
fwrite(primary_repeat_candidates, file.path(OUTPUT_DIR, "intergenic_repeat_candidates_primary.csv"))
fwrite(all_candidates, file.path(OUTPUT_DIR, "intergenic_blast_supported_candidates_all.csv"))
fwrite(cross_only_homologs, file.path(OUTPUT_DIR, "intergenic_conserved_homologs_cross_genome_only.csv"))
fwrite(primary_family_members, file.path(OUTPUT_DIR, "primary_repeat_family_members.csv"))
fwrite(primary_family_summary, file.path(OUTPUT_DIR, "primary_repeat_family_summary.csv"))
fwrite(primary_repeat_family_crossgenome_support, file.path(OUTPUT_DIR, "primary_repeat_family_crossgenome_support.csv"))
fwrite(cross_homolog_cluster_members, file.path(OUTPUT_DIR, "cross_homolog_cluster_members_exploratory.csv"))
fwrite(cross_homolog_cluster_summary, file.path(OUTPUT_DIR, "cross_homolog_cluster_summary_exploratory.csv"))
fwrite(repeat_candidate_summary_by_genome, file.path(OUTPUT_DIR, "repeat_candidate_summary_by_genome.csv"))

# Full intergenic table with clean flags.
flag_cols <- c(
  "blast_id", "blast_supported_candidate", "primary_repeat_candidate",
  "cross_genome_only_homolog_candidate", "repeat_support_class",
  "primary_repeat_family_id", "n_blast_partner_regions", "n_blast_partner_genomes",
  "n_within_genome_pairs", "n_cross_genome_pairs", "n_cross_genome_partner_genomes",
  "best_align_bp", "best_pident", "best_bitscore", "best_evalue"
)

candidate_flags <- copy(all_candidates)
if (nrow(primary_repeat_candidates) > 0L && "primary_repeat_family_id" %in% names(primary_repeat_candidates)) {
  pfam_map <- primary_repeat_candidates[, .(blast_id, primary_repeat_family_id)]
  candidate_flags <- merge(candidate_flags, pfam_map, by = "blast_id", all.x = TRUE)
} else {
  candidate_flags[, primary_repeat_family_id := NA_character_]
}

flag_subset <- candidate_flags[, intersect(flag_cols, names(candidate_flags)), with = FALSE]
intergenic_repeat_annotated <- merge(intergenic_all, flag_subset, by = "blast_id", all.x = TRUE)
intergenic_repeat_annotated[is.na(blast_supported_candidate), blast_supported_candidate := FALSE]
intergenic_repeat_annotated[is.na(primary_repeat_candidate), primary_repeat_candidate := FALSE]
intergenic_repeat_annotated[is.na(cross_genome_only_homolog_candidate), cross_genome_only_homolog_candidate := FALSE]
intergenic_repeat_annotated[is.na(repeat_support_class), repeat_support_class := "not_blast_supported"]

fwrite(intergenic_repeat_annotated, file.path(OUTPUT_DIR, "intergenic_regions_with_repeat_flags.csv"))

# Compatibility summaries using old filenames, but explicitly primary.
fwrite(primary_family_members, file.path(OUTPUT_DIR, "repeat_family_members.csv"))
fwrite(primary_family_summary, file.path(OUTPUT_DIR, "repeat_family_summary.csv"))

# -----------------------------------------------------------------------------
# 10. Optional DuckDB output
# -----------------------------------------------------------------------------

duckdb_written <- FALSE
if (WRITE_DUCKDB && requireNamespace("duckdb", quietly = TRUE) && requireNamespace("DBI", quietly = TRUE)) {
  duckdb_path <- file.path(OUTPUT_DIR, "repeat_tables.duckdb")
  con <- DBI::dbConnect(duckdb::duckdb(), dbdir = duckdb_path, read_only = FALSE)
  on.exit(try(DBI::dbDisconnect(con, shutdown = TRUE), silent = TRUE), add = TRUE)

  DBI::dbWriteTable(con, "intergenic_blast_id_map", blast_id_map, overwrite = TRUE)
  DBI::dbWriteTable(con, "blast_raw_hits", blast_raw, overwrite = TRUE)
  DBI::dbWriteTable(con, "blast_filtered_hits", blast_filtered, overwrite = TRUE)
  DBI::dbWriteTable(con, "blast_filtered_best_pairs", blast_best_pairs, overwrite = TRUE)
  DBI::dbWriteTable(con, "blast_primary_within_genome_best_pairs", primary_within_pairs, overwrite = TRUE)
  DBI::dbWriteTable(con, "blast_cross_genome_best_pairs", cross_genome_pairs, overwrite = TRUE)
  DBI::dbWriteTable(con, "intergenic_repeat_candidates", primary_repeat_candidates, overwrite = TRUE)
  DBI::dbWriteTable(con, "intergenic_repeat_candidates_primary", primary_repeat_candidates, overwrite = TRUE)
  DBI::dbWriteTable(con, "intergenic_blast_supported_candidates_all", all_candidates, overwrite = TRUE)
  DBI::dbWriteTable(con, "intergenic_conserved_homologs_cross_genome_only", cross_only_homologs, overwrite = TRUE)
  DBI::dbWriteTable(con, "primary_repeat_family_members", primary_family_members, overwrite = TRUE)
  DBI::dbWriteTable(con, "primary_repeat_family_summary", primary_family_summary, overwrite = TRUE)
  DBI::dbWriteTable(con, "primary_repeat_family_crossgenome_support", primary_repeat_family_crossgenome_support, overwrite = TRUE)
  DBI::dbWriteTable(con, "cross_homolog_cluster_members_exploratory", cross_homolog_cluster_members, overwrite = TRUE)
  DBI::dbWriteTable(con, "cross_homolog_cluster_summary_exploratory", cross_homolog_cluster_summary, overwrite = TRUE)
  DBI::dbWriteTable(con, "repeat_candidate_summary_by_genome", repeat_candidate_summary_by_genome, overwrite = TRUE)
  DBI::dbWriteTable(con, "intergenic_regions_with_repeat_flags", intergenic_repeat_annotated, overwrite = TRUE)
  duckdb_written <- TRUE
}

# -----------------------------------------------------------------------------
# 11. Report
# -----------------------------------------------------------------------------

RUN_END <- Sys.time()
elapsed_sec <- as.numeric(difftime(RUN_END, RUN_START, units = "secs"))

n_raw <- nrow(blast_raw)
n_filtered <- nrow(blast_filtered)
n_best_pairs <- nrow(blast_best_pairs)
n_within_pairs <- nrow(primary_within_pairs)
n_cross_pairs <- nrow(cross_genome_pairs)
n_primary_repeat_candidates <- nrow(primary_repeat_candidates)
n_cross_only_homologs <- nrow(cross_only_homologs)
n_all_candidates <- nrow(all_candidates)
n_primary_families <- nrow(primary_family_summary)
n_primary_families_cross_supported <- if (nrow(primary_family_summary) > 0L) {
  sum(primary_family_summary$family_scope == "within_genome_repeat_family_with_cross_genome_support", na.rm = TRUE)
} else 0L

report_lines <- c(
  "# Script 04 self-BLAST intergenic repeat report",
  "",
  paste0("Script version: ", SCRIPT_VERSION),
  paste0("Run start: ", RUN_START),
  paste0("Run end: ", RUN_END),
  paste0("Elapsed seconds: ", round(elapsed_sec, 2)),
  "",
  "## Purpose",
  "This script defines BLAST-supported recurrent intergenic repeat candidates from the Script 03 intergenic opportunity space.",
  "",
  "## Potato-mode boundary",
  "- Script 03 = all intergenic regions.",
  "- Script 04 = BLAST-defined repeat/homology layer.",
  "- Primary repeat candidates require within-genome recurrence.",
  "- Cross-genome-only matches are retained as conserved intergenic homologs / sensitivity candidates, not primary repeats.",
  "- This script does not define hairpins, function, recombination mechanism, or phage-host causality.",
  "",
  "## BLAST/filter parameters",
  paste0("- BLAST task: ", BLAST_TASK),
  paste0("- BLAST DUST: ", BLAST_DUST),
  paste0("- Cores: ", PARALLEL_CORES),
  paste0("- Broad minimum alignment length: ", MIN_ALIGN_BP, " bp"),
  paste0("- Broad minimum percent identity: ", MIN_PIDENT),
  paste0("- Broad maximum e-value: ", MAX_EVALUE),
  paste0("- Broad minimum one-side coverage: ", MIN_ONE_SIDE_COV),
  paste0("- Primary repeat requires within-genome recurrence: ", PRIMARY_REQUIRES_WITHIN_GENOME),
  paste0("- Primary minimum alignment length: ", PRIMARY_MIN_ALIGN_BP, " bp"),
  paste0("- Primary minimum percent identity: ", PRIMARY_MIN_PIDENT),
  paste0("- Primary maximum e-value: ", PRIMARY_MAX_EVALUE),
  "",
  "## Results",
  paste0("- Total intergenic regions loaded: ", nrow(intergenic_all)),
  paste0("- BLAST-eligible intergenic regions: ", nrow(blast_eligible)),
  paste0("- Raw BLAST hits parsed: ", n_raw),
  paste0("- Filtered BLAST HSPs: ", n_filtered),
  paste0("- Filtered best undirected pairs, all scopes: ", n_best_pairs),
  paste0("- Primary within-genome best pairs: ", n_within_pairs),
  paste0("- Cross-genome best pairs retained as homology/support: ", n_cross_pairs),
  paste0("- Primary repeat candidate intergenic regions: ", n_primary_repeat_candidates),
  paste0("- Cross-genome-only conserved intergenic homolog candidates: ", n_cross_only_homologs),
  paste0("- All BLAST-supported candidates including cross-only homologs: ", n_all_candidates),
  paste0("- Primary within-genome repeat families: ", n_primary_families),
  paste0("- Primary families with cross-genome support: ", n_primary_families_cross_supported),
  paste0("- DuckDB written: ", duckdb_written),
  "",
  "## Main downstream table",
  "Use `intergenic_repeat_candidates.csv` for Script 05. It now contains PRIMARY within-genome repeat candidates only.",
  "",
  "## Sensitivity/exploratory tables",
  "- `intergenic_blast_supported_candidates_all.csv`: primary repeats plus cross-genome-only homologs.",
  "- `intergenic_conserved_homologs_cross_genome_only.csv`: conserved intergenic homolog candidates that lack within-genome recurrence.",
  "- `cross_homolog_cluster_summary_exploratory.csv`: exploratory cross-genome homology clusters; do not interpret as repeat families.",
  "",
  "## Next step",
  "Script 05 should scan PRIMARY BLAST-defined repeat candidates for hairpin/stem-loop structure. Cross-genome-only homologs can be scanned as a sensitivity layer if desired."
)

writeLines(report_lines, file.path(OUTPUT_DIR, "04_self_blast_repeat_report.md"))

message("\nScript 04 complete.")
message("Output directory: ", OUTPUT_DIR)
message("Primary repeat candidate regions: ", n_primary_repeat_candidates)
message("Cross-genome-only conserved homolog candidates: ", n_cross_only_homologs)
message("Primary repeat families: ", n_primary_families)
message("Report: ", file.path(OUTPUT_DIR, "04_self_blast_repeat_report.md"))

###############################################################################
# End Script 04
###############################################################################
