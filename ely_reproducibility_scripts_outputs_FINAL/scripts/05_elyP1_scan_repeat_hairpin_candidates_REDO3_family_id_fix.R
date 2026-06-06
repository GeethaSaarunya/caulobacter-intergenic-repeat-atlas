############################################################
# 05_elyP1_scan_repeat_hairpin_candidates.R
# REDO2: zero-column DuckDB table guard + explicit empty schemas
#
# Ely Paper 1 / thesis-derived Caulobacter analysis
# Script 05: FAST/parallel scan of BLAST-defined primary
# intergenic repeat candidates for predicted hairpin-forming
# inverted-repeat structures.
#
# Potato-mode boundary:
#   - Script 03 defined all intergenic regions.
#   - Script 04 defined PRIMARY repeats using WITHIN-GENOME
#     BLAST recurrence.
#   - Script 05 identifies COMPUTATIONALLY PREDICTED
#     hairpin-forming repeat candidates.
#   - This script does NOT validate RNA structures, function,
#     recombination mechanisms, or phage-host causality.
#
# Speed improvements in this redo:
#   - Uses the primary repeat table only when available.
#   - Falls back to filtering within-genome-supported repeats if an
#     older broad Script 04 table is present.
#   - Parallelizes by chunks, not one candidate per worker.
#   - Writes per-chunk checkpoint CSVs so reruns can resume.
#   - Uses a faster default scan mode with transparent parameters.
#   - Writes final/result tables to DuckDB when available.
#   - REDO2: guards against zero-column empty tables during DuckDB writes.
############################################################

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("Package 'data.table' is required. Install with install.packages('data.table').")
  }
})

library(data.table)

############################################################
# 0. Working directory and project paths
############################################################

setwd("~/Desktop/Ely")

PROJECT_DIR <- getwd()
PROJECT_OUTPUT_DIR <- file.path(PROJECT_DIR, "outputs_elyP1_paper1_thesis")
INPUT_DIR_04 <- file.path(PROJECT_OUTPUT_DIR, "04_intergenic_repeats")
OUTPUT_DIR <- file.path(PROJECT_OUTPUT_DIR, "05_hairpin_candidates")
CHUNK_DIR <- file.path(OUTPUT_DIR, "hairpin_scan_chunks")
LOG_DIR <- file.path(PROJECT_OUTPUT_DIR, "logs")

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(CHUNK_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(LOG_DIR, recursive = TRUE, showWarnings = FALSE)

message("Starting Script 05: FAST parallel scan for predicted hairpin-forming repeat candidates")
message("Project directory: ", PROJECT_DIR)
message("Input directory: ", INPUT_DIR_04)
message("Output directory: ", OUTPUT_DIR)

############################################################
# 1. Configurable parameters
############################################################

get_env_int <- function(name, default) {
  val <- Sys.getenv(name, unset = NA_character_)
  if (is.na(val) || !nzchar(val)) return(as.integer(default))
  out <- suppressWarnings(as.integer(val))
  if (is.na(out)) as.integer(default) else out
}

get_env_num <- function(name, default) {
  val <- Sys.getenv(name, unset = NA_character_)
  if (is.na(val) || !nzchar(val)) return(as.numeric(default))
  out <- suppressWarnings(as.numeric(val))
  if (is.na(out)) as.numeric(default) else out
}

get_env_chr <- function(name, default) {
  val <- Sys.getenv(name, unset = NA_character_)
  if (is.na(val) || !nzchar(val)) return(default)
  val
}

get_env_logical <- function(name, default) {
  val <- tolower(Sys.getenv(name, unset = NA_character_))
  if (is.na(val) || !nzchar(val)) return(isTRUE(default))
  val %in% c("true", "t", "1", "yes", "y")
}

PARALLEL_CORES <- get_env_int("ELYP1_CORES", max(1L, parallel::detectCores(logical = TRUE) - 2L))
PARALLEL_BACKEND <- get_env_chr("ELYP1_PARALLEL_BACKEND", "multicore")
CHUNK_SIZE <- get_env_int("ELYP1_HAIRPIN_CHUNK_SIZE", 75L)
RESUME_CHUNKS <- get_env_logical("ELYP1_HAIRPIN_RESUME_CHUNKS", TRUE)
FORCE_RESCAN <- get_env_logical("ELYP1_HAIRPIN_FORCE_RESCAN", FALSE)

# Scan mode.
# fast = sensible default for thesis-scale candidate screening.
# exhaustive = closer to the original broad grid scan.
SCAN_MODE <- tolower(get_env_chr("ELYP1_HAIRPIN_SCAN_MODE", "fast"))
if (!SCAN_MODE %in% c("fast", "exhaustive")) SCAN_MODE <- "fast"

if (SCAN_MODE == "fast") {
  DEFAULT_MAX_STEM <- 16L
  DEFAULT_MAX_LOOP <- 20L
  DEFAULT_MAX_RAW <- 10L
  DEFAULT_SEED_FILTER <- TRUE
  DEFAULT_SEED_BP <- 4L
  DEFAULT_MAX_SCAN_SEQ_BP <- 1000L
} else {
  DEFAULT_MAX_STEM <- 30L
  DEFAULT_MAX_LOOP <- 30L
  DEFAULT_MAX_RAW <- 25L
  DEFAULT_SEED_FILTER <- FALSE
  DEFAULT_SEED_BP <- 0L
  DEFAULT_MAX_SCAN_SEQ_BP <- 0L  # 0 = no cap
}

# Hairpin scan defaults. Transparent and configurable.
MIN_STEM_BP <- get_env_int("ELYP1_HAIRPIN_MIN_STEM_BP", 6L)
MAX_STEM_BP <- get_env_int("ELYP1_HAIRPIN_MAX_STEM_BP", DEFAULT_MAX_STEM)
MIN_LOOP_BP <- get_env_int("ELYP1_HAIRPIN_MIN_LOOP_BP", 3L)
MAX_LOOP_BP <- get_env_int("ELYP1_HAIRPIN_MAX_LOOP_BP", DEFAULT_MAX_LOOP)
MAX_MISMATCHES <- get_env_int("ELYP1_HAIRPIN_MAX_MISMATCHES", 2L)
MIN_ARM_IDENTITY <- get_env_num("ELYP1_HAIRPIN_MIN_ARM_IDENTITY", 0.75)
MAX_RAW_PER_REPEAT <- get_env_int("ELYP1_HAIRPIN_MAX_RAW_PER_REPEAT", DEFAULT_MAX_RAW)
USE_SEED_FILTER <- get_env_logical("ELYP1_HAIRPIN_USE_SEED_FILTER", DEFAULT_SEED_FILTER)
SEED_BP <- get_env_int("ELYP1_HAIRPIN_SEED_BP", DEFAULT_SEED_BP)
MAX_SCAN_SEQ_BP <- get_env_int("ELYP1_HAIRPIN_MAX_SCAN_SEQ_BP", DEFAULT_MAX_SCAN_SEQ_BP)

# Stringent tier defaults.
STRINGENT_MIN_STEM_BP <- get_env_int("ELYP1_HAIRPIN_STRINGENT_MIN_STEM_BP", 8L)
STRINGENT_MAX_LOOP_BP <- get_env_int("ELYP1_HAIRPIN_STRINGENT_MAX_LOOP_BP", 20L)
STRINGENT_MAX_MISMATCHES <- get_env_int("ELYP1_HAIRPIN_STRINGENT_MAX_MISMATCHES", 1L)
STRINGENT_MIN_ARM_IDENTITY <- get_env_num("ELYP1_HAIRPIN_STRINGENT_MIN_ARM_IDENTITY", 0.875)
STRINGENT_MIN_STEM_GC <- get_env_num("ELYP1_HAIRPIN_STRINGENT_MIN_STEM_GC", 0.25)
STRINGENT_MAX_STEM_GC <- get_env_num("ELYP1_HAIRPIN_STRINGENT_MAX_STEM_GC", 0.85)

# Low-complexity controls.
MIN_WINDOW_ENTROPY <- get_env_num("ELYP1_HAIRPIN_MIN_WINDOW_ENTROPY", 1.00)
MAX_HOMOPOLYMER_FRACTION <- get_env_num("ELYP1_HAIRPIN_MAX_HOMOPOLYMER_FRACTION", 0.70)

# Minimum sequence length to scan.
MIN_REPEAT_SEQ_BP <- get_env_int("ELYP1_HAIRPIN_MIN_REPEAT_SEQ_BP", (2L * MIN_STEM_BP + MIN_LOOP_BP))

config <- data.table(
  parameter = c(
    "SCAN_MODE", "PARALLEL_CORES", "PARALLEL_BACKEND", "CHUNK_SIZE",
    "RESUME_CHUNKS", "FORCE_RESCAN", "MIN_STEM_BP", "MAX_STEM_BP",
    "MIN_LOOP_BP", "MAX_LOOP_BP", "MAX_MISMATCHES", "MIN_ARM_IDENTITY",
    "MAX_RAW_PER_REPEAT", "USE_SEED_FILTER", "SEED_BP", "MAX_SCAN_SEQ_BP",
    "STRINGENT_MIN_STEM_BP", "STRINGENT_MAX_LOOP_BP",
    "STRINGENT_MAX_MISMATCHES", "STRINGENT_MIN_ARM_IDENTITY",
    "STRINGENT_MIN_STEM_GC", "STRINGENT_MAX_STEM_GC",
    "MIN_WINDOW_ENTROPY", "MAX_HOMOPOLYMER_FRACTION", "MIN_REPEAT_SEQ_BP"
  ),
  value = as.character(c(
    SCAN_MODE, PARALLEL_CORES, PARALLEL_BACKEND, CHUNK_SIZE,
    RESUME_CHUNKS, FORCE_RESCAN, MIN_STEM_BP, MAX_STEM_BP,
    MIN_LOOP_BP, MAX_LOOP_BP, MAX_MISMATCHES, MIN_ARM_IDENTITY,
    MAX_RAW_PER_REPEAT, USE_SEED_FILTER, SEED_BP, MAX_SCAN_SEQ_BP,
    STRINGENT_MIN_STEM_BP, STRINGENT_MAX_LOOP_BP,
    STRINGENT_MAX_MISMATCHES, STRINGENT_MIN_ARM_IDENTITY,
    STRINGENT_MIN_STEM_GC, STRINGENT_MAX_STEM_GC,
    MIN_WINDOW_ENTROPY, MAX_HOMOPOLYMER_FRACTION, MIN_REPEAT_SEQ_BP
  ))
)

fwrite(config, file.path(OUTPUT_DIR, "hairpin_scan_config.csv"))

message("Scan mode: ", SCAN_MODE)
message("Stem range: ", MIN_STEM_BP, "-", MAX_STEM_BP, " bp; loop range: ", MIN_LOOP_BP, "-", MAX_LOOP_BP, " bp")
message("Chunk size: ", CHUNK_SIZE, "; cores: ", PARALLEL_CORES)
message("Seed filter: ", USE_SEED_FILTER, if (USE_SEED_FILTER) paste0(" (", SEED_BP, " bp)") else "")
message("Max scan seq bp: ", ifelse(MAX_SCAN_SEQ_BP <= 0L, "no cap", as.character(MAX_SCAN_SEQ_BP)))

############################################################
# 2. Input files and candidate loading
############################################################

candidate_file <- file.path(INPUT_DIR_04, "intergenic_repeat_candidates.csv")
primary_candidate_file <- file.path(INPUT_DIR_04, "intergenic_repeat_candidates_primary.csv")
sequence_fasta_file <- file.path(INPUT_DIR_04, "intergenic_repeat_candidate_sequences.fasta")
primary_sequence_fasta_file <- file.path(INPUT_DIR_04, "primary_intergenic_repeat_candidate_sequences.fasta")

if (file.exists(primary_candidate_file)) {
  candidate_file_to_use <- primary_candidate_file
} else if (file.exists(candidate_file)) {
  candidate_file_to_use <- candidate_file
} else {
  stop("Could not find Script 04 repeat candidate file. Expected: ", primary_candidate_file, " or ", candidate_file)
}

message("Candidate table: ", candidate_file_to_use)
repeat_candidates <- fread(candidate_file_to_use)
if (nrow(repeat_candidates) == 0L) stop("Repeat candidate table is empty. Script 05 cannot continue.")

# Potato-safe fallback: if an older broad Script 04 table is accidentally used,
# restrict to within-genome-supported repeats before scanning.
if (!file.exists(primary_candidate_file)) {
  before_n <- nrow(repeat_candidates)
  if ("n_within_genome_pairs" %in% names(repeat_candidates)) {
    repeat_candidates <- repeat_candidates[as.integer(n_within_genome_pairs) > 0L]
  } else if ("repeat_support_class" %in% names(repeat_candidates)) {
    repeat_candidates <- repeat_candidates[repeat_support_class %in% c("within_genome_only", "within_and_cross_genome")]
  }
  message("Primary file not found; fallback filtered broad candidates from ", before_n, " to ", nrow(repeat_candidates), " within-genome-supported candidates.")
}

if (nrow(repeat_candidates) == 0L) stop("No within-genome-supported repeat candidates remain for hairpin scanning.")

# Make sure we have a stable primary key.
if (!"repeat_candidate_id" %in% names(repeat_candidates)) {
  repeat_candidates[, repeat_candidate_id := sprintf("RC%06d", seq_len(.N))]
}

# Harmonize repeat-family column names from Script 04.
# Script 04 uses primary_repeat_family_id for the primary within-genome
# recurrent-repeat families. Script 05 uses repeat_family_id internally so
# hairpin windows, family summaries, FASTA files, and DuckDB tables all carry
# the same family identifier.
if (!"repeat_family_id" %in% names(repeat_candidates)) {
  if ("primary_repeat_family_id" %in% names(repeat_candidates)) {
    repeat_candidates[, repeat_family_id := as.character(primary_repeat_family_id)]
  } else if ("family_id" %in% names(repeat_candidates)) {
    repeat_candidates[, repeat_family_id := as.character(family_id)]
  } else {
    repeat_candidates[, repeat_family_id := NA_character_]
  }
} else {
  repeat_candidates[, repeat_family_id := as.character(repeat_family_id)]
  if ("primary_repeat_family_id" %in% names(repeat_candidates)) {
    repeat_candidates[is.na(repeat_family_id) | !nzchar(repeat_family_id),
                      repeat_family_id := as.character(primary_repeat_family_id)]
  }
}

############################################################
# 3. FASTA parser and sequence resolver
############################################################

read_fasta_simple <- function(path) {
  if (is.na(path) || !file.exists(path)) return(data.table())
  lines <- readLines(path, warn = FALSE)
  if (length(lines) == 0L) return(data.table())
  header_idx <- grep("^>", lines)
  if (length(header_idx) == 0L) return(data.table())
  out <- vector("list", length(header_idx))
  for (i in seq_along(header_idx)) {
    start <- header_idx[i]
    end <- if (i < length(header_idx)) header_idx[i + 1L] - 1L else length(lines)
    header <- sub("^>", "", lines[start])
    seq_lines <- lines[(start + 1L):end]
    seq_lines <- seq_lines[!grepl("^>", seq_lines)]
    seq <- toupper(gsub("[^A-Za-z]", "", paste(seq_lines, collapse = "")))
    out[[i]] <- data.table(fasta_header = header, fasta_id = sub("\\s.*$", "", header), sequence = seq)
  }
  rbindlist(out, use.names = TRUE, fill = TRUE)
}

if (file.exists(primary_sequence_fasta_file)) {
  sequence_fasta_file_to_use <- primary_sequence_fasta_file
} else if (file.exists(sequence_fasta_file)) {
  sequence_fasta_file_to_use <- sequence_fasta_file
} else {
  sequence_fasta_file_to_use <- NA_character_
}

seq_dt <- read_fasta_simple(sequence_fasta_file_to_use)
sequence_source <- NA_character_

if ("sequence" %in% names(repeat_candidates) && any(nzchar(repeat_candidates$sequence), na.rm = TRUE)) {
  repeat_candidates[, sequence := toupper(gsub("[^A-Za-z]", "", sequence))]
  sequence_source <- "candidate_table_sequence_column"
} else if (nrow(seq_dt) > 0L) {
  join_done <- FALSE
  possible_id_cols <- intersect(
    c("fasta_id", "blast_id", "intergenic_blast_id", "repeat_candidate_id", "intergenic_id", "query_id"),
    names(repeat_candidates)
  )
  for (id_col in possible_id_cols) {
    tmp <- merge(
      repeat_candidates,
      seq_dt[, .(fasta_id, sequence)],
      by.x = id_col,
      by.y = "fasta_id",
      all.x = TRUE,
      sort = FALSE
    )
    if ("sequence" %in% names(tmp) && sum(nzchar(tmp$sequence), na.rm = TRUE) > 0L) {
      repeat_candidates <- tmp
      join_done <- TRUE
      sequence_source <- paste0("candidate_fasta_join_by_", id_col)
      break
    }
  }
  if (!join_done) {
    if (nrow(seq_dt) == nrow(repeat_candidates)) {
      repeat_candidates[, sequence := seq_dt$sequence]
      sequence_source <- "candidate_fasta_assigned_by_row_order"
      warning("FASTA IDs did not match candidate columns; assigned sequences by row order because row counts matched.")
    } else {
      stop("Could not join FASTA sequences to repeat candidates. Add a sequence column or ensure FASTA IDs match.")
    }
  }
} else {
  stop("No sequence column found in repeat candidate table and no candidate FASTA file found.")
}

repeat_candidates[, sequence := toupper(gsub("[^ACGTN]", "N", sequence))]
repeat_candidates[, repeat_sequence_bp := as.integer(nchar(sequence))]

# For speed, optionally cap scanning length. This does not alter the original
# candidate sequence in output; it only controls the screening window.
repeat_candidates[, scan_sequence := sequence]
repeat_candidates[, scan_truncated := FALSE]
if (MAX_SCAN_SEQ_BP > 0L) {
  repeat_candidates[repeat_sequence_bp > MAX_SCAN_SEQ_BP, `:=`(
    scan_sequence = substr(sequence, 1L, MAX_SCAN_SEQ_BP),
    scan_truncated = TRUE
  )]
}
repeat_candidates[, scan_sequence_bp := as.integer(nchar(scan_sequence))]
repeat_candidates[, scan_eligible := !is.na(scan_sequence) & nzchar(scan_sequence) & scan_sequence_bp >= MIN_REPEAT_SEQ_BP]

fwrite(repeat_candidates, file.path(OUTPUT_DIR, "repeat_candidate_sequences_for_hairpin_scan.csv"))

message("Sequence source: ", sequence_source)
message("Repeat candidates loaded for scan: ", nrow(repeat_candidates))
message("Scan-eligible repeat candidates: ", sum(repeat_candidates$scan_eligible, na.rm = TRUE))
message("Truncated for fast screening: ", sum(repeat_candidates$scan_truncated, na.rm = TRUE))

############################################################
# 4. Hairpin scan helper functions
############################################################

revcomp_dna <- function(x) {
  chars <- strsplit(toupper(x), "", fixed = TRUE)[[1]]
  comp <- chartr("ACGTN", "TGCAN", chars)
  paste(rev(comp), collapse = "")
}

count_mismatches <- function(a, b) {
  aa <- strsplit(a, "", fixed = TRUE)[[1]]
  bb <- strsplit(b, "", fixed = TRUE)[[1]]
  if (length(aa) != length(bb)) return(Inf)
  bad <- !(aa %in% c("A", "C", "G", "T")) | !(bb %in% c("A", "C", "G", "T"))
  sum((aa != bb) | bad)
}

gc_fraction <- function(x) {
  chars <- strsplit(toupper(x), "", fixed = TRUE)[[1]]
  valid <- chars %in% c("A", "C", "G", "T")
  if (!any(valid)) return(NA_real_)
  mean(chars[valid] %in% c("G", "C"))
}

shannon_entropy_dna <- function(x) {
  chars <- strsplit(toupper(x), "", fixed = TRUE)[[1]]
  chars <- chars[chars %in% c("A", "C", "G", "T")]
  if (length(chars) == 0L) return(0)
  p <- table(chars) / length(chars)
  as.numeric(-sum(p * log2(p)))
}

max_homopolymer_fraction <- function(x) {
  chars <- strsplit(toupper(x), "", fixed = TRUE)[[1]]
  n <- length(chars)
  if (n == 0L) return(1)
  r <- rle(chars)
  as.numeric(max(r$lengths) / n)
}

score_hairpin <- function(stem_len, loop_len, mismatches, arm_identity, stem_gc, entropy) {
  as.numeric(
    (stem_len * arm_identity) +
      (2 * stem_len) -
      (2.5 * mismatches) -
      (0.05 * loop_len) +
      ifelse(is.na(stem_gc), 0, stem_gc) +
      ifelse(is.na(entropy), 0, 0.2 * entropy)
  )
}

empty_hairpin_dt <- function() {
  data.table(
    repeat_candidate_id = character(), genome_id = character(), intergenic_id = character(),
    repeat_family_id = character(), repeat_sequence_bp = integer(), scan_sequence_bp = integer(),
    scan_truncated = logical(), hairpin_start_in_repeat = integer(), hairpin_end_in_repeat = integer(),
    hairpin_total_bp = integer(), stem_bp = integer(), loop_bp = integer(), mismatches = integer(),
    arm_identity = numeric(), stem_gc_fraction = numeric(), window_entropy = numeric(),
    homopolymer_fraction = numeric(), low_complexity_flag = logical(), hairpin_score = numeric(),
    left_arm_sequence = character(), loop_sequence = character(), right_arm_sequence = character(),
    right_arm_reverse_complement = character(), hairpin_window_sequence = character()
  )
}

scan_one_repeat_for_hairpins <- function(row) {
  seq <- row$scan_sequence
  n <- nchar(seq)
  if (is.na(seq) || !nzchar(seq) || is.na(n) || n < MIN_REPEAT_SEQ_BP) {
    return(empty_hairpin_dt())
  }

  results <- list()
  k <- 0L

  max_stem_here <- min(MAX_STEM_BP, floor((n - MIN_LOOP_BP) / 2L))
  if (max_stem_here < MIN_STEM_BP) return(empty_hairpin_dt())

  for (stem_len in seq.int(MIN_STEM_BP, max_stem_here)) {
    for (loop_len in seq.int(MIN_LOOP_BP, MAX_LOOP_BP)) {
      total_len <- (2L * stem_len) + loop_len
      if (total_len > n) next
      last_start <- n - total_len + 1L
      if (last_start < 1L) next

      for (start_pos in seq_len(last_start)) {
        left_start <- start_pos
        left_end <- start_pos + stem_len - 1L
        loop_start <- left_end + 1L
        loop_end <- loop_start + loop_len - 1L
        right_start <- loop_end + 1L
        right_end <- right_start + stem_len - 1L

        left_arm <- substr(seq, left_start, left_end)
        right_arm <- substr(seq, right_start, right_end)
        rc_right <- revcomp_dna(right_arm)

        if (USE_SEED_FILTER && SEED_BP > 0L && stem_len >= SEED_BP) {
          # Fast prefilter: require a short exact complementary seed.
          # This is a screening acceleration, not a validation criterion.
          if (substr(left_arm, 1L, SEED_BP) != substr(rc_right, 1L, SEED_BP)) next
        }

        mismatches <- count_mismatches(left_arm, rc_right)
        if (!is.finite(mismatches)) next
        if (mismatches > MAX_MISMATCHES) next
        arm_identity <- as.numeric((stem_len - mismatches) / stem_len)
        if (arm_identity < MIN_ARM_IDENTITY) next

        loop_seq <- substr(seq, loop_start, loop_end)
        window_seq <- substr(seq, left_start, right_end)
        entropy <- shannon_entropy_dna(window_seq)
        homopolymer_frac <- max_homopolymer_fraction(window_seq)
        low_complexity <- isTRUE(entropy < MIN_WINDOW_ENTROPY) || isTRUE(homopolymer_frac > MAX_HOMOPOLYMER_FRACTION)
        stem_gc <- gc_fraction(paste0(left_arm, right_arm))
        hairpin_score <- score_hairpin(stem_len, loop_len, mismatches, arm_identity, stem_gc, entropy)

        k <- k + 1L
        results[[k]] <- data.table(
          repeat_candidate_id = row$repeat_candidate_id,
          genome_id = if ("genome_id" %in% names(row)) row$genome_id else NA_character_,
          intergenic_id = if ("intergenic_id" %in% names(row)) row$intergenic_id else NA_character_,
          repeat_family_id = if ("repeat_family_id" %in% names(row)) row$repeat_family_id else NA_character_,
          repeat_sequence_bp = as.integer(row$repeat_sequence_bp),
          scan_sequence_bp = as.integer(row$scan_sequence_bp),
          scan_truncated = as.logical(row$scan_truncated),
          hairpin_start_in_repeat = as.integer(left_start),
          hairpin_end_in_repeat = as.integer(right_end),
          hairpin_total_bp = as.integer(total_len),
          stem_bp = as.integer(stem_len),
          loop_bp = as.integer(loop_len),
          mismatches = as.integer(mismatches),
          arm_identity = as.numeric(arm_identity),
          stem_gc_fraction = as.numeric(stem_gc),
          window_entropy = as.numeric(entropy),
          homopolymer_fraction = as.numeric(homopolymer_frac),
          low_complexity_flag = as.logical(low_complexity),
          hairpin_score = as.numeric(hairpin_score),
          left_arm_sequence = left_arm,
          loop_sequence = loop_seq,
          right_arm_sequence = right_arm,
          right_arm_reverse_complement = rc_right,
          hairpin_window_sequence = window_seq
        )
      }
    }
  }

  if (length(results) == 0L) return(empty_hairpin_dt())
  dt <- rbindlist(results, use.names = TRUE, fill = TRUE)
  setorder(dt, -hairpin_score, mismatches, -stem_bp, loop_bp)
  if (nrow(dt) > MAX_RAW_PER_REPEAT) dt <- dt[seq_len(MAX_RAW_PER_REPEAT)]
  dt
}

scan_chunk <- function(chunk_dt, chunk_id) {
  out_path <- file.path(CHUNK_DIR, sprintf("hairpin_raw_chunk_%04d.csv", chunk_id))
  err_path <- file.path(CHUNK_DIR, sprintf("hairpin_error_chunk_%04d.txt", chunk_id))

  if (isTRUE(RESUME_CHUNKS) && !isTRUE(FORCE_RESCAN) && file.exists(out_path)) {
    loaded <- tryCatch(fread(out_path), error = function(e) empty_hairpin_dt())
    if (is.null(loaded) || ncol(loaded) == 0L) loaded <- empty_hairpin_dt()
    return(loaded)
  }

  res <- tryCatch({
    row_results <- vector("list", nrow(chunk_dt))
    for (i in seq_len(nrow(chunk_dt))) {
      row_results[[i]] <- scan_one_repeat_for_hairpins(chunk_dt[i])
    }
    ans <- rbindlist(row_results, use.names = TRUE, fill = TRUE)
    if (nrow(ans) == 0L) ans <- empty_hairpin_dt()
    fwrite(ans, out_path)
    ans
  }, error = function(e) {
    writeLines(conditionMessage(e), err_path)
    warning("Chunk ", chunk_id, " failed: ", conditionMessage(e))
    empty_hairpin_dt()
  })
  res
}

############################################################
# 5. Chunked parallel scan
############################################################

scan_input <- repeat_candidates[scan_eligible == TRUE]
if (nrow(scan_input) == 0L) stop("No scan-eligible repeat candidates found.")

# Order by longer sequences first so chunks are more balanced.
setorder(scan_input, -scan_sequence_bp)
scan_input[, chunk_id := as.integer(ceiling(seq_len(.N) / CHUNK_SIZE))]
chunk_ids <- sort(unique(scan_input$chunk_id))
chunk_list <- lapply(chunk_ids, function(k) scan_input[chunk_id == k])

run_parallel_chunks <- function(chunks, ids, cores) {
  if (length(chunks) == 0L) return(list())
  if (.Platform$OS.type == "windows" || cores <= 1L || identical(PARALLEL_BACKEND, "serial")) {
    return(Map(scan_chunk, chunks, ids))
  }
  parallel::mclapply(seq_along(chunks), function(i) scan_chunk(chunks[[i]], ids[[i]]), mc.cores = cores)
}

t0 <- Sys.time()
message("Scanning ", nrow(scan_input), " repeat candidates in ", length(chunk_list), " chunk(s) using ", PARALLEL_CORES, " core(s)...")
scan_results <- run_parallel_chunks(chunk_list, chunk_ids, PARALLEL_CORES)
elapsed_seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

hairpin_raw <- rbindlist(scan_results, use.names = TRUE, fill = TRUE)
if (nrow(hairpin_raw) > 0L) {
  hairpin_raw[, hairpin_candidate_id := sprintf("HP%07d", seq_len(.N))]
  setcolorder(hairpin_raw, c("hairpin_candidate_id", setdiff(names(hairpin_raw), "hairpin_candidate_id")))
} else {
  hairpin_raw <- empty_hairpin_dt()
  hairpin_raw[, hairpin_candidate_id := character()]
  setcolorder(hairpin_raw, c("hairpin_candidate_id", setdiff(names(hairpin_raw), "hairpin_candidate_id")))
}

fwrite(hairpin_raw, file.path(OUTPUT_DIR, "hairpin_candidates_raw_top_windows.csv"))

############################################################
# 6. Permissive and stringent hairpin tiers
############################################################

if (nrow(hairpin_raw) > 0L) {
  hairpin_raw[, permissive_hairpin :=
                stem_bp >= MIN_STEM_BP &
                loop_bp >= MIN_LOOP_BP & loop_bp <= MAX_LOOP_BP &
                mismatches <= MAX_MISMATCHES &
                arm_identity >= MIN_ARM_IDENTITY &
                low_complexity_flag == FALSE]

  hairpin_raw[, stringent_hairpin :=
                stem_bp >= STRINGENT_MIN_STEM_BP &
                loop_bp >= MIN_LOOP_BP & loop_bp <= STRINGENT_MAX_LOOP_BP &
                mismatches <= STRINGENT_MAX_MISMATCHES &
                arm_identity >= STRINGENT_MIN_ARM_IDENTITY &
                stem_gc_fraction >= STRINGENT_MIN_STEM_GC &
                stem_gc_fraction <= STRINGENT_MAX_STEM_GC &
                low_complexity_flag == FALSE]

  hairpin_permissive <- hairpin_raw[permissive_hairpin == TRUE]
  hairpin_stringent <- hairpin_raw[stringent_hairpin == TRUE]

  best_hairpin_per_repeat <- copy(hairpin_raw)
  setorder(best_hairpin_per_repeat, repeat_candidate_id, -stringent_hairpin, -permissive_hairpin, -hairpin_score, mismatches, -stem_bp, loop_bp)
  best_hairpin_per_repeat <- best_hairpin_per_repeat[, .SD[1L], by = repeat_candidate_id]
} else {
  hairpin_raw[, `:=`(permissive_hairpin = logical(), stringent_hairpin = logical())]
  hairpin_permissive <- copy(hairpin_raw)
  hairpin_stringent <- copy(hairpin_raw)
  best_hairpin_per_repeat <- copy(hairpin_raw)
}

fwrite(hairpin_permissive, file.path(OUTPUT_DIR, "hairpin_candidates_permissive.csv"))
fwrite(hairpin_stringent, file.path(OUTPUT_DIR, "hairpin_candidates_stringent.csv"))
fwrite(best_hairpin_per_repeat, file.path(OUTPUT_DIR, "best_hairpin_per_repeat_candidate.csv"))

############################################################
# 7. Join flags back to repeat candidates
############################################################

flag_dt <- data.table(repeat_candidate_id = repeat_candidates$repeat_candidate_id)
flag_dt[, any_raw_hairpin_window := repeat_candidate_id %in% hairpin_raw$repeat_candidate_id]
flag_dt[, any_permissive_hairpin := repeat_candidate_id %in% hairpin_permissive$repeat_candidate_id]
flag_dt[, any_stringent_hairpin := repeat_candidate_id %in% hairpin_stringent$repeat_candidate_id]

# Empty schema used if no best hairpin rows are found. Defined here
# before first use so fully empty scans do not crash downstream joins.
empty_best_subset <- function() {
  data.table(
    repeat_candidate_id = character(),
    best_hairpin_candidate_id = character(),
    best_hairpin_score = numeric(),
    best_stem_bp = integer(),
    best_loop_bp = integer(),
    best_mismatches = integer(),
    best_arm_identity = numeric(),
    best_stem_gc_fraction = numeric(),
    best_low_complexity_flag = logical(),
    best_permissive_hairpin = logical(),
    best_stringent_hairpin = logical()
  )
}

if (nrow(best_hairpin_per_repeat) > 0L) {
  best_subset <- best_hairpin_per_repeat[, .(
    repeat_candidate_id,
    best_hairpin_candidate_id = hairpin_candidate_id,
    best_hairpin_score = as.numeric(hairpin_score),
    best_stem_bp = as.integer(stem_bp),
    best_loop_bp = as.integer(loop_bp),
    best_mismatches = as.integer(mismatches),
    best_arm_identity = as.numeric(arm_identity),
    best_stem_gc_fraction = as.numeric(stem_gc_fraction),
    best_low_complexity_flag = as.logical(low_complexity_flag),
    best_permissive_hairpin = as.logical(permissive_hairpin),
    best_stringent_hairpin = as.logical(stringent_hairpin)
  )]
} else {
  best_subset <- empty_best_subset()
}

repeat_candidates_with_flags <- merge(repeat_candidates, flag_dt, by = "repeat_candidate_id", all.x = TRUE, sort = FALSE)
repeat_candidates_with_flags <- merge(repeat_candidates_with_flags, best_subset, by = "repeat_candidate_id", all.x = TRUE, sort = FALSE)

for (col in c("any_raw_hairpin_window", "any_permissive_hairpin", "any_stringent_hairpin")) {
  repeat_candidates_with_flags[is.na(get(col)), (col) := FALSE]
}

fwrite(repeat_candidates_with_flags, file.path(OUTPUT_DIR, "repeat_candidates_with_hairpin_flags.csv"))

############################################################
# 8. Summary tables
############################################################

safe_mean <- function(x) {
  x <- as.logical(x)
  if (length(x) == 0L || all(is.na(x))) return(NA_real_)
  as.numeric(mean(x, na.rm = TRUE))
}

empty_hairpin_summary_by_genome <- function() {
  data.table(
    genome_id = character(),
    n_primary_repeat_candidates = integer(),
    n_scan_eligible = integer(),
    n_scan_truncated = integer(),
    n_with_raw_hairpin_window = integer(),
    n_with_permissive_hairpin = integer(),
    n_with_stringent_hairpin = integer(),
    pct_with_permissive_hairpin = numeric(),
    pct_with_stringent_hairpin = numeric(),
    median_repeat_bp = numeric(),
    median_scan_bp = numeric(),
    median_best_stem_bp = numeric(),
    median_best_loop_bp = numeric(),
    median_best_arm_identity = numeric()
  )
}

empty_hairpin_summary_by_repeat_family <- function() {
  data.table(
    repeat_family_id = character(),
    n_primary_repeat_candidates = integer(),
    n_genomes = integer(),
    n_scan_truncated = integer(),
    n_with_permissive_hairpin = integer(),
    n_with_stringent_hairpin = integer(),
    pct_with_permissive_hairpin = numeric(),
    pct_with_stringent_hairpin = numeric(),
    best_family_hairpin_score = numeric(),
    max_best_stem_bp = numeric(),
    min_best_mismatches = numeric(),
    median_best_arm_identity = numeric()
  )
}


if ("genome_id" %in% names(repeat_candidates_with_flags)) {
  hairpin_summary_by_genome <- repeat_candidates_with_flags[, .(
    n_primary_repeat_candidates = as.integer(.N),
    n_scan_eligible = as.integer(sum(scan_eligible, na.rm = TRUE)),
    n_scan_truncated = as.integer(sum(scan_truncated, na.rm = TRUE)),
    n_with_raw_hairpin_window = as.integer(sum(any_raw_hairpin_window, na.rm = TRUE)),
    n_with_permissive_hairpin = as.integer(sum(any_permissive_hairpin, na.rm = TRUE)),
    n_with_stringent_hairpin = as.integer(sum(any_stringent_hairpin, na.rm = TRUE)),
    pct_with_permissive_hairpin = as.numeric(safe_mean(any_permissive_hairpin)),
    pct_with_stringent_hairpin = as.numeric(safe_mean(any_stringent_hairpin)),
    median_repeat_bp = as.numeric(median(as.numeric(repeat_sequence_bp), na.rm = TRUE)),
    median_scan_bp = as.numeric(median(as.numeric(scan_sequence_bp), na.rm = TRUE)),
    median_best_stem_bp = as.numeric(median(as.numeric(best_stem_bp), na.rm = TRUE)),
    median_best_loop_bp = as.numeric(median(as.numeric(best_loop_bp), na.rm = TRUE)),
    median_best_arm_identity = as.numeric(median(as.numeric(best_arm_identity), na.rm = TRUE))
  ), by = genome_id]
} else {
  hairpin_summary_by_genome <- empty_hairpin_summary_by_genome()
}

if ("repeat_family_id" %in% names(repeat_candidates_with_flags) &&
    any(!is.na(repeat_candidates_with_flags$repeat_family_id) & nzchar(as.character(repeat_candidates_with_flags$repeat_family_id)))) {
  family_input <- repeat_candidates_with_flags[!is.na(repeat_family_id) & nzchar(as.character(repeat_family_id))]
  hairpin_summary_by_repeat_family <- family_input[, .(
    n_primary_repeat_candidates = as.integer(.N),
    n_genomes = as.integer(uniqueN(genome_id, na.rm = TRUE)),
    n_scan_truncated = as.integer(sum(scan_truncated, na.rm = TRUE)),
    n_with_permissive_hairpin = as.integer(sum(any_permissive_hairpin, na.rm = TRUE)),
    n_with_stringent_hairpin = as.integer(sum(any_stringent_hairpin, na.rm = TRUE)),
    pct_with_permissive_hairpin = as.numeric(safe_mean(any_permissive_hairpin)),
    pct_with_stringent_hairpin = as.numeric(safe_mean(any_stringent_hairpin)),
    best_family_hairpin_score = as.numeric(max(as.numeric(best_hairpin_score), na.rm = TRUE)),
    max_best_stem_bp = as.numeric(max(as.numeric(best_stem_bp), na.rm = TRUE)),
    min_best_mismatches = as.numeric(min(as.numeric(best_mismatches), na.rm = TRUE)),
    median_best_arm_identity = as.numeric(median(as.numeric(best_arm_identity), na.rm = TRUE))
  ), by = repeat_family_id]

  for (col in c("best_family_hairpin_score", "max_best_stem_bp", "min_best_mismatches")) {
    hairpin_summary_by_repeat_family[is.infinite(get(col)), (col) := NA_real_]
  }
  setorder(hairpin_summary_by_repeat_family, -n_with_stringent_hairpin, -n_with_permissive_hairpin, -n_primary_repeat_candidates)
} else {
  hairpin_summary_by_repeat_family <- empty_hairpin_summary_by_repeat_family()
}

overall_summary <- data.table(
  metric = c(
    "scan_mode", "n_primary_repeat_candidates", "n_scan_eligible_repeat_candidates",
    "n_scan_truncated_repeat_candidates", "n_raw_hairpin_windows_top",
    "n_repeat_candidates_with_raw_hairpin_window",
    "n_permissive_hairpin_windows", "n_repeat_candidates_with_permissive_hairpin",
    "n_stringent_hairpin_windows", "n_repeat_candidates_with_stringent_hairpin",
    "n_repeat_families_total", "n_repeat_families_with_permissive_hairpin",
    "n_repeat_families_with_stringent_hairpin", "elapsed_seconds"
  ),
  value = as.character(c(
    SCAN_MODE,
    nrow(repeat_candidates_with_flags),
    sum(repeat_candidates_with_flags$scan_eligible, na.rm = TRUE),
    sum(repeat_candidates_with_flags$scan_truncated, na.rm = TRUE),
    nrow(hairpin_raw),
    sum(repeat_candidates_with_flags$any_raw_hairpin_window, na.rm = TRUE),
    nrow(hairpin_permissive),
    sum(repeat_candidates_with_flags$any_permissive_hairpin, na.rm = TRUE),
    nrow(hairpin_stringent),
    sum(repeat_candidates_with_flags$any_stringent_hairpin, na.rm = TRUE),
    if (nrow(hairpin_summary_by_repeat_family) > 0L) as.integer(nrow(hairpin_summary_by_repeat_family)) else NA_integer_,
    if (nrow(hairpin_summary_by_repeat_family) > 0L) sum(hairpin_summary_by_repeat_family$n_with_permissive_hairpin > 0, na.rm = TRUE) else NA_integer_,
    if (nrow(hairpin_summary_by_repeat_family) > 0L) sum(hairpin_summary_by_repeat_family$n_with_stringent_hairpin > 0, na.rm = TRUE) else NA_integer_,
    round(elapsed_seconds, 2)
  ))
)

fwrite(hairpin_summary_by_genome, file.path(OUTPUT_DIR, "hairpin_summary_by_genome.csv"))
fwrite(hairpin_summary_by_repeat_family, file.path(OUTPUT_DIR, "hairpin_summary_by_repeat_family.csv"))
fwrite(overall_summary, file.path(OUTPUT_DIR, "hairpin_overall_summary.csv"))

############################################################
# 9. FASTA outputs
############################################################

write_fasta_dt <- function(dt, id_col, seq_col, path, width = 80L) {
  if (nrow(dt) == 0L) {
    writeLines(character(), path)
    return(invisible(path))
  }
  con <- file(path, open = "w")
  on.exit(close(con), add = TRUE)
  for (i in seq_len(nrow(dt))) {
    id <- as.character(dt[[id_col]][i])
    seq <- as.character(dt[[seq_col]][i])
    if (is.na(seq) || !nzchar(seq)) next
    writeLines(paste0(">", id), con)
    starts <- seq(1L, nchar(seq), by = width)
    for (s in starts) writeLines(substr(seq, s, min(nchar(seq), s + width - 1L)), con)
  }
  invisible(path)
}

write_fasta_dt(hairpin_permissive, "hairpin_candidate_id", "hairpin_window_sequence", file.path(OUTPUT_DIR, "hairpin_window_sequences_permissive.fasta"))
write_fasta_dt(hairpin_stringent, "hairpin_candidate_id", "hairpin_window_sequence", file.path(OUTPUT_DIR, "hairpin_window_sequences_stringent.fasta"))
write_fasta_dt(repeat_candidates_with_flags[any_permissive_hairpin == TRUE], "repeat_candidate_id", "sequence", file.path(OUTPUT_DIR, "repeat_candidate_sequences_with_permissive_hairpin.fasta"))

############################################################
# 10. Optional DuckDB output
############################################################

duckdb_written <- FALSE
if (requireNamespace("DBI", quietly = TRUE) && requireNamespace("duckdb", quietly = TRUE)) {
  duckdb_path <- file.path(OUTPUT_DIR, "hairpin_tables.duckdb")
  if (file.exists(duckdb_path)) unlink(duckdb_path)
  con <- DBI::dbConnect(duckdb::duckdb(), dbdir = duckdb_path)
  on.exit({ try(DBI::dbDisconnect(con, shutdown = TRUE), silent = TRUE) }, add = TRUE)

  ensure_duckdb_writeable <- function(x) {
    # DuckDB cannot write a data.frame/data.table with zero columns.
    # This guard keeps truly empty outputs explicit and prevents rapi_register_df errors.
    if (is.null(x)) return(data.frame(no_rows_placeholder = logical()))
    x <- as.data.frame(x)
    if (ncol(x) == 0L) x <- data.frame(no_rows_placeholder = logical())
    x
  }

  safe_db_write_table <- function(con, name, value) {
    value <- ensure_duckdb_writeable(value)
    DBI::dbWriteTable(con, name, value, overwrite = TRUE)
    invisible(TRUE)
  }

  safe_db_write_table(con, "hairpin_scan_config", config)
  safe_db_write_table(con, "repeat_candidates_with_hairpin_flags", repeat_candidates_with_flags)
  safe_db_write_table(con, "hairpin_candidates_raw_top_windows", hairpin_raw)
  safe_db_write_table(con, "hairpin_candidates_permissive", hairpin_permissive)
  safe_db_write_table(con, "hairpin_candidates_stringent", hairpin_stringent)
  safe_db_write_table(con, "best_hairpin_per_repeat_candidate", best_hairpin_per_repeat)
  safe_db_write_table(con, "hairpin_summary_by_genome", hairpin_summary_by_genome)
  safe_db_write_table(con, "hairpin_summary_by_repeat_family", hairpin_summary_by_repeat_family)
  safe_db_write_table(con, "hairpin_overall_summary", overall_summary)
  duckdb_written <- TRUE
}

############################################################
# 11. Report
############################################################

get_metric <- function(name) {
  val <- overall_summary[metric == name, value]
  if (length(val) == 0L) return(NA_character_)
  val[1]
}

report_lines <- c(
  "# Ely Paper 1 Script 05 Report: Predicted Hairpin-Forming Repeat Candidates",
  "",
  paste0("Run time: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("Project directory: `", PROJECT_DIR, "`"),
  paste0("Input directory: `", INPUT_DIR_04, "`"),
  paste0("Output directory: `", OUTPUT_DIR, "`"),
  "",
  "## Potato-mode boundary",
  "",
  "This script identifies computationally predicted hairpin-forming windows within BLAST-defined primary intergenic repeat candidates.",
  "It does not validate RNA secondary structure, function, recombination mechanism, or phage-host causality.",
  "",
  "## Speed/parallelization notes",
  "",
  paste0("Scan mode: `", SCAN_MODE, "`"),
  paste0("Parallel cores: ", PARALLEL_CORES),
  paste0("Chunk size: ", CHUNK_SIZE),
  paste0("Chunk checkpoint directory: `", CHUNK_DIR, "`"),
  paste0("Resume chunks: ", RESUME_CHUNKS),
  paste0("Use seed filter: ", USE_SEED_FILTER, if (USE_SEED_FILTER) paste0(" (", SEED_BP, " bp seed)") else ""),
  paste0("Max scan sequence bp: ", ifelse(MAX_SCAN_SEQ_BP <= 0L, "no cap", as.character(MAX_SCAN_SEQ_BP))),
  "",
  "## Main results",
  "",
  paste0("Primary repeat candidates scanned table rows: ", get_metric("n_primary_repeat_candidates")),
  paste0("Scan-eligible repeat candidates: ", get_metric("n_scan_eligible_repeat_candidates")),
  paste0("Scan-truncated candidates: ", get_metric("n_scan_truncated_repeat_candidates")),
  paste0("Top raw predicted hairpin windows retained: ", get_metric("n_raw_hairpin_windows_top")),
  paste0("Repeat candidates with permissive predicted hairpin: ", get_metric("n_repeat_candidates_with_permissive_hairpin")),
  paste0("Repeat candidates with stringent predicted hairpin: ", get_metric("n_repeat_candidates_with_stringent_hairpin")),
  paste0("Repeat families with permissive predicted hairpin: ", get_metric("n_repeat_families_with_permissive_hairpin")),
  paste0("Repeat families with stringent predicted hairpin: ", get_metric("n_repeat_families_with_stringent_hairpin")),
  paste0("Elapsed seconds: ", get_metric("elapsed_seconds")),
  paste0("DuckDB written: ", duckdb_written),
  "DuckDB empty-table guard: enabled",
  "",
  "## Main outputs",
  "",
  "- `hairpin_candidates_raw_top_windows.csv`",
  "- `hairpin_candidates_permissive.csv`",
  "- `hairpin_candidates_stringent.csv`",
  "- `best_hairpin_per_repeat_candidate.csv`",
  "- `repeat_candidates_with_hairpin_flags.csv`",
  "- `hairpin_summary_by_genome.csv`",
  "- `hairpin_summary_by_repeat_family.csv`",
  "- `hairpin_overall_summary.csv`",
  "- `hairpin_tables.duckdb` if DuckDB is available",
  "",
  "## Manuscript-safe wording",
  "",
  "Use: `predicted hairpin-forming repeat candidates` or `candidate inverted-repeat stem-loop structures`.",
  "Avoid: `validated hairpins`, `functional RNA structures`, `recombination mechanism`, or `phage-host causal element` unless later analyses directly support those claims.",
  "",
  "## Reproducibility note",
  "",
  "The default `fast` mode is a screening pass. For a sensitivity analysis, rerun with:",
  "",
  "```r",
  "Sys.setenv(ELYP1_HAIRPIN_SCAN_MODE = \"exhaustive\")",
  "Sys.setenv(ELYP1_HAIRPIN_FORCE_RESCAN = \"true\")",
  "source(\"05_elyP1_scan_repeat_hairpin_candidates.R\")",
  "```"
)

writeLines(report_lines, file.path(OUTPUT_DIR, "05_hairpin_scan_report.md"))

############################################################
# 12. Console summary
############################################################

message("Script 05 complete.")
message("Output directory: ", OUTPUT_DIR)
message("Primary repeat candidates: ", nrow(repeat_candidates_with_flags))
message("Scan-eligible repeat candidates: ", sum(repeat_candidates_with_flags$scan_eligible, na.rm = TRUE))
message("Scan-truncated repeat candidates: ", sum(repeat_candidates_with_flags$scan_truncated, na.rm = TRUE))
message("Repeat candidates with permissive predicted hairpin: ", sum(repeat_candidates_with_flags$any_permissive_hairpin, na.rm = TRUE))
message("Repeat candidates with stringent predicted hairpin: ", sum(repeat_candidates_with_flags$any_stringent_hairpin, na.rm = TRUE))
message("Elapsed seconds: ", round(elapsed_seconds, 2))
message("Report: ", file.path(OUTPUT_DIR, "05_hairpin_scan_report.md"))
