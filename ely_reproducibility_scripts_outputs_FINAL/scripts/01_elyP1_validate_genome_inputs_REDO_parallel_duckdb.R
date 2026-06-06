
# ==============================================================================
# Ely Paper 1 thesis: Conserved Intergenic Hairpin-Forming Structures in Caulobacter
# Script 01: Validate genome inputs
# File name: 01_elyP1_validate_genome_inputs.R
# ------------------------------------------------------------------------------
# Purpose:
#   Validate that the six Paper 1 FASTA and GenBank files are present, readable,
#   internally consistent, and appropriate to carry forward into annotation,
#   intergenic-region, and hairpin-candidate analyses.
#
# User working directory:
#   setwd("~/Desktop/Ely")
#
# REDO notes:
#   - Fixes the prior feature-count bug:
#       Error in feature_count_lookup[[key]] : subscript out of bounds
#     Missing GenBank feature keys now return 0, never an error.
#   - Parallelizes genome-level validation where appropriate.
#   - Writes the final QC tables to CSV and, if duckdb + DBI are installed,
#     also writes a DuckDB QC database for downstream scripts.
#
# Potato-mode rule:
#   Script 01 is an input audit only.
#   It does NOT define intergenic regions.
#   It does NOT identify hairpin candidates.
#   It does NOT call repeats functional.
#   It does NOT make phage-host claims.
#
# Main outputs:
#   outputs_elyP1_paper1_thesis/01_genome_qc/genome_qc_summary.csv
#   outputs_elyP1_paper1_thesis/01_genome_qc/genome_feature_count_summary.csv
#   outputs_elyP1_paper1_thesis/01_genome_qc/genome_sequence_comparison.csv
#   outputs_elyP1_paper1_thesis/01_genome_qc/input_file_checksums.csv
#   outputs_elyP1_paper1_thesis/01_genome_qc/genome_input_qc.duckdb   optional
# ===============================================================================

# ---- 0. Working directory ----------------------------------------------------

setwd("~/Desktop/Ely")
PROJECT_ROOT <- normalizePath("~/Desktop/Ely", winslash = "/", mustWork = TRUE)

# ---- 1. Package setup --------------------------------------------------------

required_pkgs <- c("data.table")
missing_pkgs <- required_pkgs[
  !vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_pkgs) > 0) {
  stop(
    "Missing required package(s): ", paste(missing_pkgs, collapse = ", "),
    "\nInstall with: install.packages(c(",
    paste(sprintf('"%s"', missing_pkgs), collapse = ", "), "))",
    call. = FALSE
  )
}

suppressPackageStartupMessages(library(data.table))

HAS_DUCKDB <- requireNamespace("duckdb", quietly = TRUE) &&
  requireNamespace("DBI", quietly = TRUE)

if (!HAS_DUCKDB) {
  message(
    "Optional DuckDB output is disabled because package(s) duckdb and/or DBI are not installed. ",
    "CSV/RDS outputs will still be written. To enable DuckDB: install.packages(c('duckdb','DBI'))"
  )
}

# ---- 2. Locate Script 00 configuration --------------------------------------

OUTPUT_ROOT <- file.path(PROJECT_ROOT, "outputs_elyP1_paper1_thesis")
CONFIG_DIR  <- file.path(OUTPUT_ROOT, "00_run_config")
QC_DIR      <- file.path(OUTPUT_ROOT, "01_genome_qc")
LOG_DIR     <- file.path(OUTPUT_ROOT, "logs")

for (dir_i in c(OUTPUT_ROOT, CONFIG_DIR, QC_DIR, LOG_DIR)) {
  if (!dir.exists(dir_i)) dir.create(dir_i, recursive = TRUE, showWarnings = FALSE)
}

config_rds <- file.path(CONFIG_DIR, "elyP1_config.rds")
manifest_file <- file.path(CONFIG_DIR, "genome_manifest.csv")

if (file.exists(config_rds)) {
  config <- readRDS(config_rds)
  if (!is.null(config$genome_manifest_file)) manifest_file <- config$genome_manifest_file
  if (!is.null(config$output_root)) OUTPUT_ROOT <- config$output_root
  if (!is.null(config$config_dir)) CONFIG_DIR <- config$config_dir
  if (!is.null(config$log_dir)) LOG_DIR <- config$log_dir
  QC_DIR <- file.path(OUTPUT_ROOT, "01_genome_qc")
  if (!dir.exists(QC_DIR)) dir.create(QC_DIR, recursive = TRUE, showWarnings = FALSE)
} else {
  warning(
    "Could not find elyP1_config.rds from Script 00. ",
    "Falling back to default paths under ~/Desktop/Ely. ",
    "Best practice: run 00_elyP1_project_confog.R before Script 01."
  )
}

if (!file.exists(manifest_file)) {
  stop(
    "Genome manifest not found at: ", manifest_file,
    "\nRun 00_elyP1_project_confog.R first.",
    call. = FALSE
  )
}

# ---- 3. Settings -------------------------------------------------------------

STRICT_STOP_ON_FAIL <- TRUE

# Set cores with environment variable if desired, e.g. Sys.setenv(ELYP1_CORES = 4).
# For six genomes, using 2-4 cores is usually enough.
requested_cores <- suppressWarnings(as.integer(Sys.getenv("ELYP1_CORES", unset = NA_character_)))
available_cores <- tryCatch(parallel::detectCores(logical = TRUE), error = function(e) 1L)
if (is.na(available_cores) || available_cores < 1L) available_cores <- 1L
PARALLEL_CORES <- if (!is.na(requested_cores) && requested_cores > 0L) {
  min(requested_cores, available_cores)
} else {
  min(max(1L, available_cores - 1L), 4L)
}

# Characters allowed in nucleotide sequence strings.
IUPAC_DNA_ALLOWED <- c(
  "A", "C", "G", "T", "N",
  "R", "Y", "S", "W", "K", "M",
  "B", "D", "H", "V"
)

# Feature keys to carry into the compact QC summary.
FEATURE_KEYS_OF_INTEREST <- c(
  "source",
  "gene",
  "CDS",
  "tRNA",
  "rRNA",
  "ncRNA",
  "tmRNA",
  "misc_RNA",
  "repeat_region",
  "mobile_element",
  "regulatory",
  "misc_feature",
  "pseudogene"
)

# ---- 4. Helper functions -----------------------------------------------------

stamp <- function() {
  format(Sys.time(), "%Y%m%d_%H%M%S")
}

first_non_null <- function(x, fallback) {
  if (is.null(x)) fallback else x
}

safe_norm <- function(path, must_work = FALSE) {
  if (is.na(path) || !nzchar(path)) return(NA_character_)
  if (!file.exists(path) && must_work) return(NA_character_)
  if (!file.exists(path)) return(path)
  normalizePath(path, winslash = "/", mustWork = TRUE)
}

find_first_existing_file <- function(filename, candidate_dirs) {
  if (is.na(filename) || !nzchar(filename)) return(NA_character_)
  candidate_paths <- file.path(candidate_dirs, filename)
  existing <- candidate_paths[file.exists(candidate_paths)]
  if (length(existing) == 0) return(NA_character_)
  normalizePath(existing[[1]], winslash = "/", mustWork = TRUE)
}

resolve_manifest_path <- function(path_col_value, filename, candidate_dirs) {
  if (!is.na(path_col_value) && nzchar(path_col_value) && file.exists(path_col_value)) {
    return(normalizePath(path_col_value, winslash = "/", mustWork = TRUE))
  }
  find_first_existing_file(filename, candidate_dirs)
}

file_info_dt <- function(path, genome_id, file_type) {
  if (is.na(path) || !file.exists(path)) {
    return(data.table(
      genome_id = genome_id,
      file_type = file_type,
      path = path,
      exists = FALSE,
      size_bytes = NA_real_,
      md5 = NA_character_,
      modified_time = as.POSIXct(NA)
    ))
  }

  info <- file.info(path)
  data.table(
    genome_id = genome_id,
    file_type = file_type,
    path = normalizePath(path, winslash = "/", mustWork = TRUE),
    exists = TRUE,
    size_bytes = as.numeric(info$size),
    md5 = as.character(tools::md5sum(path)),
    modified_time = as.POSIXct(info$mtime)
  )
}

collapse_sequence_lines <- function(lines) {
  seq <- paste(lines, collapse = "")
  seq <- gsub("\\s+", "", seq)
  seq <- gsub("[0-9]", "", seq)
  toupper(seq)
}

sequence_stats <- function(seq) {
  if (is.na(seq)) {
    return(list(
      length_bp = NA_integer_,
      gc_fraction = NA_real_,
      n_count = NA_integer_,
      ambiguous_count = NA_integer_,
      invalid_count = NA_integer_
    ))
  }

  if (!nzchar(seq)) {
    return(list(
      length_bp = 0L,
      gc_fraction = NA_real_,
      n_count = 0L,
      ambiguous_count = 0L,
      invalid_count = 0L
    ))
  }

  chars <- strsplit(seq, "", fixed = TRUE)[[1]]
  n_total <- length(chars)
  valid <- chars %in% IUPAC_DNA_ALLOWED
  gc <- chars %in% c("G", "C")
  ambiguous <- chars %in% setdiff(IUPAC_DNA_ALLOWED, c("A", "C", "G", "T"))

  list(
    length_bp = as.integer(n_total),
    gc_fraction = round(sum(gc, na.rm = TRUE) / n_total, 6),
    n_count = as.integer(sum(chars == "N", na.rm = TRUE)),
    ambiguous_count = as.integer(sum(ambiguous, na.rm = TRUE)),
    invalid_count = as.integer(sum(!valid, na.rm = TRUE))
  )
}

read_fasta_basic <- function(path) {
  lines <- readLines(path, warn = FALSE)
  header_idx <- grep("^>", lines)

  if (length(header_idx) == 0) {
    stop("No FASTA header found in: ", path, call. = FALSE)
  }

  seqs <- vector("list", length(header_idx))
  headers <- sub("^>", "", lines[header_idx])

  for (i in seq_along(header_idx)) {
    start <- header_idx[i] + 1L
    end <- if (i < length(header_idx)) header_idx[i + 1L] - 1L else length(lines)
    seqs[[i]] <- if (start > end) "" else collapse_sequence_lines(lines[start:end])
  }

  record_lengths <- vapply(seqs, nchar, integer(1), type = "chars", allowNA = FALSE)
  combined_seq <- paste(unlist(seqs, use.names = FALSE), collapse = "")
  stats <- sequence_stats(combined_seq)

  list(
    n_records = length(headers),
    record_ids = sub("\\s.*$", "", headers),
    headers = headers,
    record_lengths = record_lengths,
    sequence = combined_seq,
    total_bp = stats$length_bp,
    gc_fraction = stats$gc_fraction,
    n_count = stats$n_count,
    ambiguous_count = stats$ambiguous_count,
    invalid_count = stats$invalid_count
  )
}

extract_definition <- function(lines) {
  def_idx <- grep("^DEFINITION", lines)
  if (length(def_idx) == 0) return(NA_character_)
  def_idx <- def_idx[1]

  stop_idx <- grep("^(ACCESSION|VERSION|KEYWORDS|SOURCE)", lines)
  stop_idx <- stop_idx[stop_idx > def_idx]
  end_idx <- if (length(stop_idx) > 0) stop_idx[1] - 1L else def_idx

  def_lines <- lines[def_idx:end_idx]
  def_lines[1] <- sub("^DEFINITION\\s+", "", def_lines[1])
  if (length(def_lines) > 1) def_lines[-1] <- trimws(def_lines[-1])
  out <- paste(trimws(def_lines), collapse = " ")
  gsub("\\s+", " ", out)
}

parse_locus_line <- function(locus_line) {
  parts <- strsplit(trimws(locus_line), "\\s+")[[1]]

  locus_name <- if (length(parts) >= 2) parts[2] else NA_character_
  locus_bp <- suppressWarnings(as.integer(if (length(parts) >= 3) parts[3] else NA_integer_))
  molecule <- if (length(parts) >= 5) parts[5] else NA_character_
  topology <- NA_character_

  if (any(tolower(parts) == "circular")) topology <- "circular"
  if (any(tolower(parts) == "linear")) topology <- "linear"

  data.table(
    gbk_locus_name = locus_name,
    gbk_locus_bp = locus_bp,
    gbk_molecule = molecule,
    gbk_topology = topology,
    gbk_locus_line = locus_line
  )
}

extract_origin_sequence <- function(lines) {
  origin_idx <- grep("^ORIGIN", lines)
  if (length(origin_idx) == 0) return(NA_character_)
  origin_idx <- origin_idx[1]

  end_idx <- grep("^//", lines)
  end_idx <- end_idx[end_idx > origin_idx]
  end_idx <- if (length(end_idx) > 0) end_idx[1] - 1L else length(lines)

  if (origin_idx + 1L > end_idx) return("")
  collapse_sequence_lines(lines[(origin_idx + 1L):end_idx])
}

extract_genbank_feature_keys <- function(lines) {
  features_idx <- grep("^FEATURES", lines)
  origin_idx <- grep("^ORIGIN", lines)

  if (length(features_idx) == 0 || length(origin_idx) == 0) {
    return(character(0))
  }

  start <- features_idx[1] + 1L
  end <- origin_idx[1] - 1L
  if (start > end) return(character(0))

  feature_lines <- lines[start:end]

  # Feature key starts at GenBank feature-table indentation, then a key, then a location.
  # Qualifier lines begin with slash and are ignored.
  key_lines <- grep("^     [A-Za-z][A-Za-z0-9_'-]*\\s+", feature_lines, value = TRUE)
  keys <- sub("^     ([A-Za-z][A-Za-z0-9_'-]*)\\s+.*$", "\\1", key_lines)
  keys[nzchar(keys)]
}

feature_counts_from_keys <- function(keys) {
  if (length(keys) == 0) {
    return(data.table(feature_key = character(0), n = integer(0)))
  }
  out <- as.data.table(table(keys))
  setnames(out, c("feature_key", "n"))
  out[, n := as.integer(n)]
  out[]
}

# Critical bug fix: absent feature keys return 0 instead of throwing a subscript error.
get_feature_n <- function(feature_counts, key) {
  if (is.null(feature_counts) || nrow(feature_counts) == 0L) return(0L)
  val <- feature_counts[feature_key == key, n]
  if (length(val) == 0L || is.na(val[1])) return(0L)
  as.integer(val[1])
}

read_gbk_basic <- function(path) {
  lines <- readLines(path, warn = FALSE)

  locus_line <- grep("^LOCUS", lines, value = TRUE)
  locus_dt <- if (length(locus_line) > 0) {
    parse_locus_line(locus_line[1])
  } else {
    data.table(
      gbk_locus_name = NA_character_,
      gbk_locus_bp = NA_integer_,
      gbk_molecule = NA_character_,
      gbk_topology = NA_character_,
      gbk_locus_line = NA_character_
    )
  }

  accession_line <- grep("^ACCESSION", lines, value = TRUE)
  version_line <- grep("^VERSION", lines, value = TRUE)
  source_line <- grep("^SOURCE", lines, value = TRUE)
  organism_line <- grep("^  ORGANISM", lines, value = TRUE)

  accession <- if (length(accession_line) > 0) {
    parts <- strsplit(trimws(accession_line[1]), "\\s+")[[1]]
    if (length(parts) >= 2) parts[2] else NA_character_
  } else NA_character_

  version <- if (length(version_line) > 0) {
    parts <- strsplit(trimws(version_line[1]), "\\s+")[[1]]
    if (length(parts) >= 2) parts[2] else NA_character_
  } else NA_character_

  source <- if (length(source_line) > 0) {
    sub("^SOURCE\\s+", "", source_line[1])
  } else NA_character_

  organism <- if (length(organism_line) > 0) {
    sub("^  ORGANISM\\s+", "", organism_line[1])
  } else NA_character_

  origin_seq <- extract_origin_sequence(lines)
  origin_stats <- sequence_stats(origin_seq)
  keys <- extract_genbank_feature_keys(lines)
  feature_counts <- feature_counts_from_keys(keys)

  list(
    locus = locus_dt,
    accession = accession,
    version = version,
    definition = extract_definition(lines),
    source = source,
    organism = organism,
    origin_sequence = origin_seq,
    origin_bp = origin_stats$length_bp,
    origin_gc_fraction = origin_stats$gc_fraction,
    origin_n_count = origin_stats$n_count,
    origin_ambiguous_count = origin_stats$ambiguous_count,
    origin_invalid_count = origin_stats$invalid_count,
    feature_keys = keys,
    feature_counts = feature_counts,
    n_lines = length(lines),
    has_origin = !is.na(origin_seq)
  )
}

qc_status_from_flags <- function(input_present, length_ok, sequence_ok, feature_ok, invalid_ok) {
  if (!isTRUE(input_present)) return("FAIL_missing_input")
  if (!isTRUE(length_ok)) return("FAIL_length_mismatch")
  if (!isTRUE(invalid_ok)) return("FAIL_invalid_sequence_characters")
  if (!isTRUE(feature_ok)) return("WARN_no_CDS_features")
  if (is.na(sequence_ok)) return("PASS_length_only_sequence_not_compared")
  if (!isTRUE(sequence_ok)) return("FAIL_sequence_mismatch")
  "PASS"
}

parallel_lapply <- function(X, FUN, ..., cores = 1L) {
  cores <- min(as.integer(cores), length(X))
  if (length(X) == 0L) return(list())
  if (cores <= 1L) return(lapply(X, FUN, ...))

  # macOS/Linux: forked parallelism is simple and works well for independent genome files.
  # Windows or unsupported platforms: fall back to serial to avoid brittle cluster-export logic.
  if (.Platform$OS.type != "windows") {
    return(parallel::mclapply(X, FUN, ..., mc.cores = cores, mc.preschedule = FALSE))
  }

  message("Parallel validation requested, but Windows detected. Falling back to serial lapply for portability.")
  lapply(X, FUN, ...)
}

write_duckdb_qc <- function(db_path, tables) {
  if (!HAS_DUCKDB) return(FALSE)

  con <- DBI::dbConnect(duckdb::duckdb(), dbdir = db_path, read_only = FALSE)
  on.exit({
    try(DBI::dbDisconnect(con, shutdown = TRUE), silent = TRUE)
  }, add = TRUE)

  for (nm in names(tables)) {
    DBI::dbWriteTable(con, nm, as.data.frame(tables[[nm]]), overwrite = TRUE)
  }

  # Tiny indexes, useful if later scripts join by genome_id.
  for (nm in names(tables)) {
    if ("genome_id" %in% names(tables[[nm]])) {
      try(DBI::dbExecute(con, sprintf("CREATE INDEX IF NOT EXISTS idx_%s_genome_id ON %s(genome_id)", nm, nm)), silent = TRUE)
    }
  }

  TRUE
}

# ---- 5. Read manifest and resolve input paths --------------------------------

manifest <- fread(manifest_file)

required_manifest_cols <- c("genome_id", "fasta_filename", "gbk_filename")
missing_manifest_cols <- setdiff(required_manifest_cols, names(manifest))
if (length(missing_manifest_cols) > 0L) {
  stop(
    "Genome manifest is missing required columns: ", paste(missing_manifest_cols, collapse = ", "),
    call. = FALSE
  )
}

if ("include_in_paper1" %in% names(manifest)) {
  manifest <- manifest[isTRUE(include_in_paper1) | include_in_paper1 == TRUE]
}

fasta_dirs <- c(
  file.path(PROJECT_ROOT, "data", "raw", "fasta"),
  file.path(PROJECT_ROOT, "data", "raw"),
  PROJECT_ROOT
)

gbk_dirs <- c(
  file.path(PROJECT_ROOT, "data", "raw", "gbk"),
  file.path(PROJECT_ROOT, "data", "raw"),
  PROJECT_ROOT
)

if (!"fasta_path" %in% names(manifest)) manifest[, fasta_path := NA_character_]
if (!"gbk_path" %in% names(manifest)) manifest[, gbk_path := NA_character_]

manifest[, fasta_path_resolved := mapply(
  resolve_manifest_path,
  path_col_value = fasta_path,
  filename = fasta_filename,
  MoreArgs = list(candidate_dirs = fasta_dirs),
  USE.NAMES = FALSE
)]

manifest[, gbk_path_resolved := mapply(
  resolve_manifest_path,
  path_col_value = gbk_path,
  filename = gbk_filename,
  MoreArgs = list(candidate_dirs = gbk_dirs),
  USE.NAMES = FALSE
)]

manifest[, fasta_exists_resolved := !is.na(fasta_path_resolved) & file.exists(fasta_path_resolved)]
manifest[, gbk_exists_resolved := !is.na(gbk_path_resolved) & file.exists(gbk_path_resolved)]
manifest[, input_present := fasta_exists_resolved & gbk_exists_resolved]

message("Script 01: validating ", nrow(manifest), " genome(s) with ", PARALLEL_CORES, " core(s) where possible.")

# ---- 6. File checksums -------------------------------------------------------

checksum_jobs <- rbindlist(list(
  manifest[, .(genome_id, file_type = "FASTA", path = fasta_path_resolved)],
  manifest[, .(genome_id, file_type = "GenBank", path = gbk_path_resolved)]
), use.names = TRUE)

checksum_rows <- parallel_lapply(
  seq_len(nrow(checksum_jobs)),
  function(i) file_info_dt(checksum_jobs$path[i], checksum_jobs$genome_id[i], checksum_jobs$file_type[i]),
  cores = PARALLEL_CORES
)
file_checksums <- rbindlist(checksum_rows, fill = TRUE)

# ---- 7. Parse FASTA and GenBank files ---------------------------------------

validate_one_genome <- function(row) {
  genome_id <- row$genome_id
  fasta_path <- row$fasta_path_resolved
  gbk_path <- row$gbk_path_resolved

  message("Validating genome inputs for: ", genome_id)

  empty_features <- data.table(genome_id = character(0), feature_key = character(0), n = integer(0))
  empty_seq <- data.table(genome_id = character(0))
  empty_errors <- data.table(genome_id = character(0), file_type = character(0), path = character(0), error = character(0))

  if (!isTRUE(row$input_present)) {
    qc <- data.table(
      genome_id = genome_id,
      fasta_path = fasta_path,
      gbk_path = gbk_path,
      fasta_exists = isTRUE(row$fasta_exists_resolved),
      gbk_exists = isTRUE(row$gbk_exists_resolved),
      fasta_n_records = NA_integer_,
      fasta_record_ids = NA_character_,
      fasta_record_lengths = NA_character_,
      fasta_total_bp = NA_integer_,
      fasta_gc_fraction = NA_real_,
      fasta_n_count = NA_integer_,
      fasta_ambiguous_count = NA_integer_,
      fasta_invalid_count = NA_integer_,
      gbk_locus_name = NA_character_,
      gbk_accession = NA_character_,
      gbk_version = NA_character_,
      gbk_organism = NA_character_,
      gbk_definition = NA_character_,
      gbk_locus_bp = NA_integer_,
      gbk_origin_bp = NA_integer_,
      gbk_gc_fraction = NA_real_,
      gbk_topology = NA_character_,
      gbk_molecule = NA_character_,
      gbk_has_origin = NA,
      gbk_feature_total = NA_integer_,
      gbk_source_count = NA_integer_,
      gbk_CDS_count = NA_integer_,
      gbk_gene_count = NA_integer_,
      gbk_tRNA_count = NA_integer_,
      gbk_rRNA_count = NA_integer_,
      gbk_ncRNA_count = NA_integer_,
      gbk_tmRNA_count = NA_integer_,
      gbk_misc_RNA_count = NA_integer_,
      gbk_repeat_region_count = NA_integer_,
      gbk_mobile_element_count = NA_integer_,
      gbk_regulatory_count = NA_integer_,
      gbk_misc_feature_count = NA_integer_,
      gbk_pseudogene_count = NA_integer_,
      length_match_fasta_vs_gbk_locus = NA,
      length_match_fasta_vs_gbk_origin = NA,
      sequence_exact_match = NA,
      feature_ok = NA,
      invalid_sequence_characters_ok = NA,
      qc_status = "FAIL_missing_input"
    )
    return(list(qc = qc, features = empty_features, sequence = empty_seq, errors = empty_errors))
  }

  parse_errors <- list()

  fasta_obj <- tryCatch(
    read_fasta_basic(fasta_path),
    error = function(e) {
      parse_errors[[length(parse_errors) + 1L]] <<- data.table(
        genome_id = genome_id,
        file_type = "FASTA",
        path = fasta_path,
        error = conditionMessage(e)
      )
      NULL
    }
  )

  gbk_obj <- tryCatch(
    read_gbk_basic(gbk_path),
    error = function(e) {
      parse_errors[[length(parse_errors) + 1L]] <<- data.table(
        genome_id = genome_id,
        file_type = "GenBank",
        path = gbk_path,
        error = conditionMessage(e)
      )
      NULL
    }
  )

  error_table <- if (length(parse_errors) > 0L) {
    rbindlist(parse_errors, fill = TRUE)
  } else empty_errors

  if (is.null(fasta_obj) || is.null(gbk_obj)) {
    qc <- data.table(
      genome_id = genome_id,
      fasta_path = fasta_path,
      gbk_path = gbk_path,
      fasta_exists = TRUE,
      gbk_exists = TRUE,
      fasta_n_records = if (!is.null(fasta_obj)) fasta_obj$n_records else NA_integer_,
      fasta_record_ids = if (!is.null(fasta_obj)) paste(fasta_obj$record_ids, collapse = ";") else NA_character_,
      fasta_record_lengths = if (!is.null(fasta_obj)) paste(fasta_obj$record_lengths, collapse = ";") else NA_character_,
      fasta_total_bp = if (!is.null(fasta_obj)) fasta_obj$total_bp else NA_integer_,
      fasta_gc_fraction = if (!is.null(fasta_obj)) fasta_obj$gc_fraction else NA_real_,
      fasta_n_count = if (!is.null(fasta_obj)) fasta_obj$n_count else NA_integer_,
      fasta_ambiguous_count = if (!is.null(fasta_obj)) fasta_obj$ambiguous_count else NA_integer_,
      fasta_invalid_count = if (!is.null(fasta_obj)) fasta_obj$invalid_count else NA_integer_,
      gbk_locus_name = if (!is.null(gbk_obj)) gbk_obj$locus$gbk_locus_name else NA_character_,
      gbk_accession = if (!is.null(gbk_obj)) gbk_obj$accession else NA_character_,
      gbk_version = if (!is.null(gbk_obj)) gbk_obj$version else NA_character_,
      gbk_organism = if (!is.null(gbk_obj)) gbk_obj$organism else NA_character_,
      gbk_definition = if (!is.null(gbk_obj)) gbk_obj$definition else NA_character_,
      gbk_locus_bp = if (!is.null(gbk_obj)) gbk_obj$locus$gbk_locus_bp else NA_integer_,
      gbk_origin_bp = if (!is.null(gbk_obj)) gbk_obj$origin_bp else NA_integer_,
      gbk_gc_fraction = if (!is.null(gbk_obj)) gbk_obj$origin_gc_fraction else NA_real_,
      gbk_topology = if (!is.null(gbk_obj)) gbk_obj$locus$gbk_topology else NA_character_,
      gbk_molecule = if (!is.null(gbk_obj)) gbk_obj$locus$gbk_molecule else NA_character_,
      gbk_has_origin = if (!is.null(gbk_obj)) gbk_obj$has_origin else NA,
      gbk_feature_total = if (!is.null(gbk_obj)) length(gbk_obj$feature_keys) else NA_integer_,
      gbk_source_count = if (!is.null(gbk_obj)) get_feature_n(gbk_obj$feature_counts, "source") else NA_integer_,
      gbk_CDS_count = if (!is.null(gbk_obj)) get_feature_n(gbk_obj$feature_counts, "CDS") else NA_integer_,
      gbk_gene_count = if (!is.null(gbk_obj)) get_feature_n(gbk_obj$feature_counts, "gene") else NA_integer_,
      gbk_tRNA_count = if (!is.null(gbk_obj)) get_feature_n(gbk_obj$feature_counts, "tRNA") else NA_integer_,
      gbk_rRNA_count = if (!is.null(gbk_obj)) get_feature_n(gbk_obj$feature_counts, "rRNA") else NA_integer_,
      gbk_ncRNA_count = if (!is.null(gbk_obj)) get_feature_n(gbk_obj$feature_counts, "ncRNA") else NA_integer_,
      gbk_tmRNA_count = if (!is.null(gbk_obj)) get_feature_n(gbk_obj$feature_counts, "tmRNA") else NA_integer_,
      gbk_misc_RNA_count = if (!is.null(gbk_obj)) get_feature_n(gbk_obj$feature_counts, "misc_RNA") else NA_integer_,
      gbk_repeat_region_count = if (!is.null(gbk_obj)) get_feature_n(gbk_obj$feature_counts, "repeat_region") else NA_integer_,
      gbk_mobile_element_count = if (!is.null(gbk_obj)) get_feature_n(gbk_obj$feature_counts, "mobile_element") else NA_integer_,
      gbk_regulatory_count = if (!is.null(gbk_obj)) get_feature_n(gbk_obj$feature_counts, "regulatory") else NA_integer_,
      gbk_misc_feature_count = if (!is.null(gbk_obj)) get_feature_n(gbk_obj$feature_counts, "misc_feature") else NA_integer_,
      gbk_pseudogene_count = if (!is.null(gbk_obj)) get_feature_n(gbk_obj$feature_counts, "pseudogene") else NA_integer_,
      length_match_fasta_vs_gbk_locus = NA,
      length_match_fasta_vs_gbk_origin = NA,
      sequence_exact_match = NA,
      feature_ok = NA,
      invalid_sequence_characters_ok = NA,
      qc_status = "FAIL_parse_error"
    )
    return(list(qc = qc, features = empty_features, sequence = empty_seq, errors = error_table))
  }

  feature_counts <- copy(gbk_obj$feature_counts)
  if (nrow(feature_counts) > 0L) {
    feature_counts[, genome_id := genome_id]
    setcolorder(feature_counts, c("genome_id", "feature_key", "n"))
  } else {
    feature_counts <- empty_features
  }

  length_match_locus <- !is.na(gbk_obj$locus$gbk_locus_bp) &&
    fasta_obj$total_bp == gbk_obj$locus$gbk_locus_bp

  length_match_origin <- !is.na(gbk_obj$origin_bp) &&
    fasta_obj$total_bp == gbk_obj$origin_bp

  sequence_exact_match <- NA
  if (!is.na(gbk_obj$origin_sequence) && isTRUE(length_match_origin)) {
    sequence_exact_match <- identical(fasta_obj$sequence, gbk_obj$origin_sequence)
  }

  feature_ok <- get_feature_n(gbk_obj$feature_counts, "CDS") > 0L
  invalid_sequence_characters_ok <- fasta_obj$invalid_count == 0L &&
    (is.na(gbk_obj$origin_invalid_count) || gbk_obj$origin_invalid_count == 0L)

  qc_status <- qc_status_from_flags(
    input_present = TRUE,
    length_ok = isTRUE(length_match_origin) || isTRUE(length_match_locus),
    sequence_ok = sequence_exact_match,
    feature_ok = feature_ok,
    invalid_ok = invalid_sequence_characters_ok
  )

  qc <- data.table(
    genome_id = genome_id,
    fasta_path = fasta_path,
    gbk_path = gbk_path,
    fasta_exists = TRUE,
    gbk_exists = TRUE,
    fasta_n_records = fasta_obj$n_records,
    fasta_record_ids = paste(fasta_obj$record_ids, collapse = ";"),
    fasta_record_lengths = paste(fasta_obj$record_lengths, collapse = ";"),
    fasta_total_bp = fasta_obj$total_bp,
    fasta_gc_fraction = fasta_obj$gc_fraction,
    fasta_n_count = fasta_obj$n_count,
    fasta_ambiguous_count = fasta_obj$ambiguous_count,
    fasta_invalid_count = fasta_obj$invalid_count,
    gbk_locus_name = gbk_obj$locus$gbk_locus_name,
    gbk_accession = gbk_obj$accession,
    gbk_version = gbk_obj$version,
    gbk_organism = gbk_obj$organism,
    gbk_definition = gbk_obj$definition,
    gbk_locus_bp = gbk_obj$locus$gbk_locus_bp,
    gbk_origin_bp = gbk_obj$origin_bp,
    gbk_gc_fraction = gbk_obj$origin_gc_fraction,
    gbk_topology = gbk_obj$locus$gbk_topology,
    gbk_molecule = gbk_obj$locus$gbk_molecule,
    gbk_has_origin = gbk_obj$has_origin,
    gbk_feature_total = length(gbk_obj$feature_keys),
    gbk_source_count = get_feature_n(gbk_obj$feature_counts, "source"),
    gbk_CDS_count = get_feature_n(gbk_obj$feature_counts, "CDS"),
    gbk_gene_count = get_feature_n(gbk_obj$feature_counts, "gene"),
    gbk_tRNA_count = get_feature_n(gbk_obj$feature_counts, "tRNA"),
    gbk_rRNA_count = get_feature_n(gbk_obj$feature_counts, "rRNA"),
    gbk_ncRNA_count = get_feature_n(gbk_obj$feature_counts, "ncRNA"),
    gbk_tmRNA_count = get_feature_n(gbk_obj$feature_counts, "tmRNA"),
    gbk_misc_RNA_count = get_feature_n(gbk_obj$feature_counts, "misc_RNA"),
    gbk_repeat_region_count = get_feature_n(gbk_obj$feature_counts, "repeat_region"),
    gbk_mobile_element_count = get_feature_n(gbk_obj$feature_counts, "mobile_element"),
    gbk_regulatory_count = get_feature_n(gbk_obj$feature_counts, "regulatory"),
    gbk_misc_feature_count = get_feature_n(gbk_obj$feature_counts, "misc_feature"),
    gbk_pseudogene_count = get_feature_n(gbk_obj$feature_counts, "pseudogene"),
    length_match_fasta_vs_gbk_locus = length_match_locus,
    length_match_fasta_vs_gbk_origin = length_match_origin,
    sequence_exact_match = sequence_exact_match,
    feature_ok = feature_ok,
    invalid_sequence_characters_ok = invalid_sequence_characters_ok,
    qc_status = qc_status
  )

  seq_compare <- data.table(
    genome_id = genome_id,
    fasta_total_bp = fasta_obj$total_bp,
    gbk_locus_bp = gbk_obj$locus$gbk_locus_bp,
    gbk_origin_bp = gbk_obj$origin_bp,
    fasta_vs_gbk_locus_delta_bp = fasta_obj$total_bp - gbk_obj$locus$gbk_locus_bp,
    fasta_vs_gbk_origin_delta_bp = fasta_obj$total_bp - gbk_obj$origin_bp,
    length_match_fasta_vs_gbk_locus = length_match_locus,
    length_match_fasta_vs_gbk_origin = length_match_origin,
    sequence_exact_match = sequence_exact_match,
    note = if (isTRUE(sequence_exact_match)) {
      "FASTA and GenBank ORIGIN sequences match exactly after removing whitespace/digits and uppercasing."
    } else if (is.na(sequence_exact_match)) {
      "Sequence was not compared because GenBank ORIGIN was unavailable or length did not match."
    } else {
      "FASTA and GenBank ORIGIN lengths match but sequence strings differ. Inspect before continuing."
    }
  )

  list(qc = qc, features = feature_counts, sequence = seq_compare, errors = error_table)
}

manifest_rows <- lapply(seq_len(nrow(manifest)), function(i) as.list(manifest[i]))
validation_results <- parallel_lapply(manifest_rows, validate_one_genome, cores = PARALLEL_CORES)

# ---- 8. Assemble QC tables ---------------------------------------------------

qc_summary <- rbindlist(lapply(validation_results, `[[`, "qc"), fill = TRUE)
feature_count_summary_long <- rbindlist(lapply(validation_results, `[[`, "features"), fill = TRUE)
sequence_comparison <- rbindlist(lapply(validation_results, `[[`, "sequence"), fill = TRUE)
parse_error_table <- rbindlist(lapply(validation_results, `[[`, "errors"), fill = TRUE)

if (nrow(parse_error_table) == 0L) {
  parse_error_table <- data.table(
    genome_id = character(0),
    file_type = character(0),
    path = character(0),
    error = character(0)
  )
}

# Wide feature table for easier review.
if (nrow(feature_count_summary_long) > 0L) {
  feature_count_summary_wide <- dcast(
    feature_count_summary_long,
    genome_id ~ feature_key,
    value.var = "n",
    fill = 0
  )
} else {
  feature_count_summary_wide <- data.table(genome_id = qc_summary$genome_id)
}

# Add explicit zero columns for features we care about if absent from all genomes.
for (key in FEATURE_KEYS_OF_INTEREST) {
  if (!key %in% names(feature_count_summary_wide)) {
    feature_count_summary_wide[, (key) := 0L]
  }
}

setorder(qc_summary, genome_id)
setorder(feature_count_summary_long, genome_id, feature_key)
setorder(feature_count_summary_wide, genome_id)
if (nrow(sequence_comparison) > 0L) setorder(sequence_comparison, genome_id)
if (nrow(file_checksums) > 0L) setorder(file_checksums, genome_id, file_type)

# ---- 9. Write CSV outputs ----------------------------------------------------

qc_summary_file <- file.path(QC_DIR, "genome_qc_summary.csv")
feature_long_file <- file.path(QC_DIR, "genome_feature_count_summary_long.csv")
feature_wide_file <- file.path(QC_DIR, "genome_feature_count_summary.csv")
sequence_comparison_file <- file.path(QC_DIR, "genome_sequence_comparison.csv")
checksums_file <- file.path(QC_DIR, "input_file_checksums.csv")
parse_errors_file <- file.path(QC_DIR, "parse_errors.csv")
validated_manifest_file <- file.path(QC_DIR, "genome_manifest_validated.csv")

data.table::fwrite(qc_summary, qc_summary_file)
data.table::fwrite(feature_count_summary_long, feature_long_file)
data.table::fwrite(feature_count_summary_wide, feature_wide_file)
data.table::fwrite(sequence_comparison, sequence_comparison_file)
data.table::fwrite(file_checksums, checksums_file)
data.table::fwrite(parse_error_table, parse_errors_file)

validated_manifest <- merge(
  manifest,
  qc_summary[, .(
    genome_id,
    fasta_total_bp,
    gbk_locus_name,
    gbk_accession,
    gbk_version,
    gbk_locus_bp,
    gbk_origin_bp,
    gbk_CDS_count,
    gbk_gene_count,
    length_match_fasta_vs_gbk_locus,
    length_match_fasta_vs_gbk_origin,
    sequence_exact_match,
    qc_status
  )],
  by = "genome_id",
  all.x = TRUE
)

data.table::fwrite(validated_manifest, validated_manifest_file)

# ---- 10. Optional DuckDB output ---------------------------------------------

duckdb_file <- file.path(QC_DIR, "genome_input_qc.duckdb")
duckdb_written <- write_duckdb_qc(
  duckdb_file,
  list(
    genome_manifest_resolved = manifest,
    genome_manifest_validated = validated_manifest,
    genome_qc_summary = qc_summary,
    genome_feature_count_summary_long = feature_count_summary_long,
    genome_feature_count_summary = feature_count_summary_wide,
    genome_sequence_comparison = sequence_comparison,
    input_file_checksums = file_checksums,
    parse_errors = parse_error_table
  )
)

# ---- 11. Markdown QC report --------------------------------------------------

n_total <- nrow(qc_summary)
n_pass <- sum(qc_summary$qc_status %in% c("PASS", "PASS_length_only_sequence_not_compared"), na.rm = TRUE)
n_warn <- sum(grepl("^WARN", qc_summary$qc_status), na.rm = TRUE)
n_fail <- sum(grepl("^FAIL", qc_summary$qc_status), na.rm = TRUE)

report_file <- file.path(QC_DIR, "01_genome_qc_report.md")

report_lines <- c(
  "# Ely Paper 1 Script 01 genome input QC report",
  "",
  paste0("Generated: ", as.character(Sys.time())),
  "",
  "## Potato-mode boundary",
  "Script 01 validates genome inputs only. It does not define repeats, intergenic regions, hairpins, conserved motif families, function, or phage-host biology.",
  "",
  "## Implementation notes",
  paste0("- Genome-level validation used up to ", PARALLEL_CORES, " core(s) where possible."),
  paste0("- DuckDB QC database written: ", if (isTRUE(duckdb_written)) "yes" else "no; CSV/RDS outputs were written instead"),
  "- Missing GenBank feature keys are coded as 0, not treated as errors.",
  "",
  "## Summary",
  paste0("- Genomes expected: ", n_total),
  paste0("- Passed input QC: ", n_pass),
  paste0("- Warnings: ", n_warn),
  paste0("- Failures: ", n_fail),
  "",
  "## QC status by genome",
  "",
  paste0(
    "- ", qc_summary$genome_id,
    ": ", qc_summary$qc_status,
    " | FASTA bp = ", qc_summary$fasta_total_bp,
    " | GBK locus bp = ", qc_summary$gbk_locus_bp,
    " | CDS = ", qc_summary$gbk_CDS_count
  ),
  "",
  "## Main output files",
  paste0("- `", qc_summary_file, "`"),
  paste0("- `", feature_wide_file, "`"),
  paste0("- `", sequence_comparison_file, "`"),
  paste0("- `", checksums_file, "`"),
  paste0("- `", validated_manifest_file, "`"),
  paste0("- `", duckdb_file, "`", if (isTRUE(duckdb_written)) "" else " optional; not written because duckdb/DBI unavailable"),
  "",
  "## Reviewer-facing interpretation",
  "If this script passes, the manuscript can state that the six genome FASTA/GenBank inputs were audited for file presence, sequence length agreement, GenBank ORIGIN agreement when available, sequence-character validity, basic annotation availability, and input checksums before downstream intergenic-region analysis.",
  "",
  "## Next script",
  "`02_elyP1_parse_genbank_features.R`"
)

writeLines(report_lines, con = report_file, useBytes = TRUE)

# ---- 12. Save RDS bundle for downstream scripts -----------------------------

qc_bundle <- list(
  project_root = PROJECT_ROOT,
  output_root = OUTPUT_ROOT,
  qc_dir = QC_DIR,
  manifest_file = manifest_file,
  validated_manifest_file = validated_manifest_file,
  qc_summary_file = qc_summary_file,
  feature_count_summary_file = feature_wide_file,
  sequence_comparison_file = sequence_comparison_file,
  checksums_file = checksums_file,
  parse_errors_file = parse_errors_file,
  duckdb_file = duckdb_file,
  duckdb_written = duckdb_written,
  parallel_cores = PARALLEL_CORES,
  qc_summary = qc_summary,
  feature_count_summary_long = feature_count_summary_long,
  feature_count_summary = feature_count_summary_wide,
  sequence_comparison = sequence_comparison,
  file_checksums = file_checksums,
  parse_errors = parse_error_table
)

qc_bundle_file <- file.path(QC_DIR, "elyP1_script01_genome_qc_bundle.rds")
saveRDS(qc_bundle, qc_bundle_file)

# ---- 13. Session information -------------------------------------------------

session_file <- file.path(
  LOG_DIR,
  paste0("session_info_01_elyP1_validate_genome_inputs_", stamp(), ".txt")
)

sink(session_file)
cat("Session info for 01_elyP1_validate_genome_inputs.R\n")
cat("Generated:", as.character(Sys.time()), "\n")
cat("PROJECT_ROOT:", PROJECT_ROOT, "\n")
cat("PARALLEL_CORES:", PARALLEL_CORES, "\n")
cat("HAS_DUCKDB:", HAS_DUCKDB, "\n\n")
print(sessionInfo())
sink()

# ---- 14. Console summary and failure guard ----------------------------------

message("\nScript 01 complete: genome input QC finished.")
message("QC summary:          ", normalizePath(qc_summary_file, winslash = "/", mustWork = TRUE))
message("Feature counts:      ", normalizePath(feature_wide_file, winslash = "/", mustWork = TRUE))
message("Sequence comparison: ", normalizePath(sequence_comparison_file, winslash = "/", mustWork = TRUE))
message("Checksums:           ", normalizePath(checksums_file, winslash = "/", mustWork = TRUE))
message("QC report:           ", normalizePath(report_file, winslash = "/", mustWork = TRUE))
message("QC bundle:           ", normalizePath(qc_bundle_file, winslash = "/", mustWork = TRUE))
message("Session info:        ", normalizePath(session_file, winslash = "/", mustWork = TRUE))

if (isTRUE(duckdb_written)) {
  message("DuckDB QC database:  ", normalizePath(duckdb_file, winslash = "/", mustWork = TRUE))
} else {
  message("DuckDB QC database:  not written; install duckdb + DBI if desired.")
}

print(qc_summary[, .(
  genome_id,
  fasta_total_bp,
  gbk_locus_bp,
  gbk_origin_bp,
  gbk_CDS_count,
  gbk_gene_count,
  gbk_misc_RNA_count,
  length_match_fasta_vs_gbk_locus,
  length_match_fasta_vs_gbk_origin,
  sequence_exact_match,
  qc_status
)])

if (nrow(parse_error_table) > 0L) {
  message("\nParse errors were detected. See: ", parse_errors_file)
  print(parse_error_table)
}

fail_rows <- qc_summary[grepl("^FAIL", qc_status)]

if (STRICT_STOP_ON_FAIL && nrow(fail_rows) > 0L) {
  failure_file <- file.path(QC_DIR, "script01_failures_blocking_downstream.csv")
  data.table::fwrite(fail_rows, failure_file)

  stop(
    "Script 01 found blocking input-QC failures. ",
    "Review: ", failure_file,
    "\nDo not continue to Script 02 until these are fixed.",
    call. = FALSE
  )
}

message("\nInput QC passed well enough to continue.")
message("Next script: 02_elyP1_parse_genbank_features.R")
