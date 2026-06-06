# ==============================================================================
# Ely Paper 1 thesis: Conserved Intergenic Hairpin-Forming Structures in Caulobacter
# Script 02: Parse GenBank features into lightweight annotation tables
# File name: 02_elyP1_parse_genbank_features.R
# ------------------------------------------------------------------------------
# Purpose:
#   Robust, reviewer-safe parsing of GenBank FEATURES blocks for the six validated
#   Caulobacter genomes. This version fixes the parallel failure mode where failed
#   workers returned try-error objects and the script then tried to extract
#   [["features"]] from them.
#
# Working directory:
#   setwd("~/Desktop/Ely")
#
# Potato-mode rule:
#   Script 02 parses annotation only. It does NOT define intergenic regions,
#   identify hairpins/repeats, infer function, or claim phage-host causality.
#
# Main outputs:
#   outputs_elyP1_paper1_thesis/02_annotations/genome_features_all.csv
#   outputs_elyP1_paper1_thesis/02_annotations/genome_features_compact.csv
#   outputs_elyP1_paper1_thesis/02_annotations/genome_feature_parts_all.csv
#   outputs_elyP1_paper1_thesis/02_annotations/genome_feature_type_counts.csv
#   outputs_elyP1_paper1_thesis/02_annotations/annotation_parse_qc_summary.csv
#   outputs_elyP1_paper1_thesis/02_annotations/annotation_parse_errors.csv
#   outputs_elyP1_paper1_thesis/02_annotations/annotation_tables.duckdb  optional
# ==============================================================================
# ---- 0. Working directory ----------------------------------------------------

setwd("~/Desktop/Ely")
PROJECT_ROOT <- normalizePath("~/Desktop/Ely", winslash = "/", mustWork = TRUE)

# ---- 1. Packages -------------------------------------------------------------

required_pkgs <- c("data.table")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop(
    "Missing required package(s): ", paste(missing_pkgs, collapse = ", "),
    "\nInstall with: install.packages(c(",
    paste(sprintf('"%s"', missing_pkgs), collapse = ", "), "))",
    call. = FALSE
  )
}
suppressPackageStartupMessages(library(data.table))

HAS_DUCKDB <- requireNamespace("duckdb", quietly = TRUE) && requireNamespace("DBI", quietly = TRUE)

# ---- 2. Paths and manifest ---------------------------------------------------

OUTPUT_ROOT <- file.path(PROJECT_ROOT, "outputs_elyP1_paper1_thesis")
CONFIG_DIR  <- file.path(OUTPUT_ROOT, "00_run_config")
QC_DIR      <- file.path(OUTPUT_ROOT, "01_genome_qc")
ANNOT_DIR   <- file.path(OUTPUT_ROOT, "02_annotations")
LOG_DIR     <- file.path(OUTPUT_ROOT, "logs")
for (d in c(OUTPUT_ROOT, CONFIG_DIR, QC_DIR, ANNOT_DIR, LOG_DIR)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

config_rds <- file.path(CONFIG_DIR, "elyP1_config.rds")
manifest_file <- file.path(CONFIG_DIR, "genome_manifest.csv")
if (file.exists(config_rds)) {
  config <- readRDS(config_rds)
  if (!is.null(config$output_root)) OUTPUT_ROOT <- config$output_root
  if (!is.null(config$config_dir)) CONFIG_DIR <- config$config_dir
  if (!is.null(config$log_dir)) LOG_DIR <- config$log_dir
  if (!is.null(config$genome_manifest_file)) manifest_file <- config$genome_manifest_file
  QC_DIR <- file.path(OUTPUT_ROOT, "01_genome_qc")
  ANNOT_DIR <- file.path(OUTPUT_ROOT, "02_annotations")
  for (d in c(QC_DIR, ANNOT_DIR, LOG_DIR)) {
    if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }
}

validated_manifest_file <- file.path(QC_DIR, "genome_manifest_validated.csv")
qc_summary_file <- file.path(QC_DIR, "genome_qc_summary.csv")

if (file.exists(validated_manifest_file)) {
  genome_manifest <- fread(validated_manifest_file)
} else if (file.exists(manifest_file)) {
  warning(
    "Validated manifest not found. Using Script 00 genome_manifest.csv. Best practice: run Script 01 first.",
    call. = FALSE
  )
  genome_manifest <- fread(manifest_file)
} else {
  stop("No genome manifest found. Run 00_elyP1_project_confog.R and 01_elyP1_validate_genome_inputs.R first.", call. = FALSE)
}

if (!all(c("genome_id", "gbk_path") %in% names(genome_manifest))) {
  stop("Manifest must contain genome_id and gbk_path. Found: ", paste(names(genome_manifest), collapse = ", "), call. = FALSE)
}

if (file.exists(qc_summary_file)) {
  qc_summary <- fread(qc_summary_file)
  if ("qc_status" %in% names(qc_summary)) {
    bad <- qc_summary[qc_status != "PASS"]
    if (nrow(bad) > 0L) {
      stop("Non-PASS genomes in Script 01 QC: ", paste(bad$genome_id, collapse = ", "), call. = FALSE)
    }
  }
}

if ("include_in_paper1" %in% names(genome_manifest)) {
  genome_manifest <- genome_manifest[include_in_paper1 %in% c(TRUE, "TRUE", "true", 1, "1")]
}

genome_manifest[, gbk_exists := !is.na(gbk_path) & file.exists(gbk_path)]
if (any(!genome_manifest$gbk_exists)) {
  print(genome_manifest[gbk_exists == FALSE, .(genome_id, gbk_path)])
  stop("One or more GenBank files are missing.", call. = FALSE)
}

# ---- 3. Runtime settings -----------------------------------------------------

available_cores <- tryCatch(parallel::detectCores(logical = TRUE), error = function(e) 1L)
if (is.na(available_cores) || available_cores < 1L) available_cores <- 1L
requested_cores <- suppressWarnings(as.integer(Sys.getenv("ELYP1_CORES", unset = NA_character_)))
PARALLEL_CORES <- if (!is.na(requested_cores) && requested_cores > 0L) {
  min(requested_cores, available_cores, nrow(genome_manifest))
} else {
  min(max(1L, available_cores - 1L), nrow(genome_manifest), 6L)
}

# Options: auto, fork, psock, serial.
# For debugging, use: Sys.setenv(ELYP1_PARALLEL_BACKEND = "serial")
PARALLEL_BACKEND <- tolower(Sys.getenv("ELYP1_PARALLEL_BACKEND", unset = "auto"))
if (!PARALLEL_BACKEND %in% c("auto", "fork", "psock", "serial")) PARALLEL_BACKEND <- "auto"

KEEP_RAW_BLOCKS <- tolower(Sys.getenv("ELYP1_KEEP_RAW_BLOCKS", unset = "false")) %in% c("true", "1", "yes")

GENIC_FEATURE_TYPES <- c("CDS", "gene", "tRNA", "rRNA", "ncRNA", "misc_RNA", "tmRNA")
CONTEXT_FEATURE_TYPES <- c("repeat_region", "mobile_element", "regulatory", "misc_feature")
FEATURE_TYPES_RELEVANT_FOR_DOWNSTREAM <- unique(c(GENIC_FEATURE_TYPES, CONTEXT_FEATURE_TYPES))

QUALIFIER_KEYS <- c(
  "locus_tag", "old_locus_tag", "gene", "product", "note", "protein_id",
  "db_xref", "mobile_element_type", "regulatory_class", "inference", "codon_start"
)

CONTEXT_FLAG_PATTERNS <- list(
  phage_like        = "phage|prophage|capsid|tail fiber|tail protein|portal protein|terminase|lysogen|virion",
  mobile_element    = "transposase|transposon|insertion sequence|integrase|recombinase|resolvase|mobile element|is element",
  recombination     = "recombination|recombinase|integrase|resolvase|xer[c,d]|site-specific",
  regulatory        = "regulat|transcription|sigma|response regulator|sensor histidine kinase|two-component|repressor|activator",
  defense_or_stress = "restriction|modification|crispr|cas[0-9]*|toxin|antitoxin|abortive infection|defense|stress|heat shock|cold shock|dna repair",
  hypothetical      = "hypothetical protein|uncharacterized protein|conserved protein of unknown function"
)

# ---- 4. Helpers --------------------------------------------------------------

`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0L || all(is.na(x))) y else x
}

empty_features_table <- function() {
  data.table(
    genome_id = character(), feature_id = character(), feature_index = integer(),
    feature_type = character(), raw_location = character(), strand = character(),
    feature_start_min = integer(), feature_end_max = integer(), feature_width_sum = integer(),
    n_location_parts = integer(), is_compound_location = logical(), is_complement = logical(),
    is_join = logical(), is_order = logical(), has_uncertain_boundary = logical(),
    any_part_crosses_origin = logical(), locus_tag = character(), old_locus_tag = character(),
    gene = character(), product = character(), note = character(), protein_id = character(),
    db_xref = character(), mobile_element_type = character(), regulatory_class = character(),
    inference = character(), codon_start = character(), has_translation = logical(), is_pseudo = logical(),
    phage_like = logical(), mobile_element = logical(), recombination = logical(),
    regulatory = logical(), defense_or_stress = logical(), hypothetical = logical(),
    block_parse_status = character(), block_error_message = character()
  )
}

empty_parts_table <- function() {
  data.table(
    genome_id = character(), feature_id = character(), feature_index = integer(), feature_type = character(),
    part_order = numeric(), part_start = integer(), part_end = integer(), part_width = integer(),
    part_strand = character(), strand = character(), part_crosses_origin = logical(), raw_location = character()
  )
}

clean_value <- function(x) {
  if (length(x) == 0L || all(is.na(x))) return(NA_character_)
  x <- paste(x, collapse = " ")
  x <- trimws(x)
  x <- sub('^"', "", x)
  x <- sub('"$', "", x)
  x <- gsub('"[[:space:]]+"', " ", x)
  x <- gsub("[[:space:]]+", " ", x)
  trimws(x)
}

extract_first_regex <- function(x, pattern, group = 1L, default = NA_character_) {
  if (length(x) == 0L || is.na(x)) return(default)
  m <- regexec(pattern, x, perl = TRUE)
  hit <- regmatches(x, m)[[1]]
  if (length(hit) >= group + 1L) hit[[group + 1L]] else default
}

extract_locus_metadata <- function(gbk_lines) {
  locus_line <- gbk_lines[grepl("^LOCUS", gbk_lines)][1] %||% NA_character_
  version_line <- gbk_lines[grepl("^VERSION", gbk_lines)][1] %||% NA_character_
  accession_line <- gbk_lines[grepl("^ACCESSION", gbk_lines)][1] %||% NA_character_
  definition_line <- gbk_lines[grepl("^DEFINITION", gbk_lines)][1] %||% NA_character_

  locus_name <- extract_first_regex(locus_line, "^LOCUS[[:space:]]+([^[:space:]]+)")
  locus_bp <- suppressWarnings(as.integer(extract_first_regex(locus_line, "^LOCUS[[:space:]]+[^[:space:]]+[[:space:]]+([0-9]+)[[:space:]]+bp")))
  molecule_type <- extract_first_regex(locus_line, "bp[[:space:]]+([^[:space:]]+)")
  topology <- if (!is.na(locus_line)) {
    if (grepl(" circular ", paste0(" ", locus_line, " "), ignore.case = TRUE)) {
      "circular"
    } else if (grepl(" linear ", paste0(" ", locus_line, " "), ignore.case = TRUE)) {
      "linear"
    } else {
      NA_character_
    }
  } else NA_character_

  data.table(
    locus_name = locus_name,
    locus_bp = locus_bp,
    molecule_type = molecule_type,
    topology = topology,
    accession = if (!is.na(accession_line)) trimws(sub("^ACCESSION[[:space:]]+", "", accession_line)) else NA_character_,
    version = if (!is.na(version_line)) trimws(sub("^VERSION[[:space:]]+", "", version_line)) else NA_character_,
    definition = if (!is.na(definition_line)) trimws(sub("^DEFINITION[[:space:]]+", "", definition_line)) else NA_character_
  )
}

get_features_section <- function(gbk_lines) {
  start_i <- grep("^FEATURES", gbk_lines)[1]
  end_i <- grep("^ORIGIN", gbk_lines)[1]
  if (is.na(start_i) || is.na(end_i) || end_i <= start_i) character() else gbk_lines[(start_i + 1L):(end_i - 1L)]
}

is_feature_start_line_vec <- function(lines) {
  n <- nchar(lines, type = "chars", allowNA = TRUE)
  ok_len <- !is.na(n) & n >= 21L
  out <- rep(FALSE, length(lines))
  key_field <- substr(lines[ok_len], 6L, 20L)
  out[ok_len] <- grepl("^ {5}\\S", lines[ok_len], perl = TRUE) &
    nzchar(trimws(key_field)) &
    !grepl("^ {21}/", lines[ok_len], perl = TRUE)
  out
}

split_feature_blocks <- function(feature_lines) {
  starts <- which(is_feature_start_line_vec(feature_lines))
  if (length(starts) == 0L) return(list())
  ends <- c(starts[-1L] - 1L, length(feature_lines))
  Map(function(a, b) feature_lines[a:b], starts, ends)
}

extract_feature_key <- function(block_lines) {
  if (length(block_lines) == 0L) return(NA_character_)
  trimws(substr(block_lines[[1]], 6L, 20L))
}

extract_location_from_block <- function(block_lines) {
  if (length(block_lines) == 0L) return(NA_character_)
  loc_bits <- trimws(substr(block_lines[[1]], 22L, nchar(block_lines[[1]])))
  if (length(block_lines) > 1L) {
    for (line in block_lines[-1L]) {
      content <- trimws(substr(line, 22L, nchar(line)))
      if (!nzchar(content)) next
      if (startsWith(content, "/")) break
      loc_bits <- c(loc_bits, content)
    }
  }
  gsub("[[:space:]]+", "", paste(loc_bits, collapse = ""))
}

location_strand <- function(location) {
  if (length(location) == 0L || is.na(location)) return(NA_character_)
  if (grepl("complement", location, fixed = TRUE)) "-" else "+"
}

parse_location_parts <- function(location, genome_bp = NA_integer_) {
  if (length(location) == 0L || is.na(location) || !nzchar(location)) return(empty_parts_table()[, .(part_order, part_start, part_end, part_width, part_strand, part_crosses_origin)])

  loc <- gsub("[<>]", "", location)
  loc <- gsub("[[:space:]]+", "", loc)
  strand <- location_strand(loc)

  range_matches <- gregexpr("([0-9]+)\\.\\.([0-9]+)", loc, perl = TRUE)[[1]]
  parts <- data.table()
  if (range_matches[1] != -1L) {
    cap_start <- attr(range_matches, "capture.start")
    cap_len <- attr(range_matches, "capture.length")
    start_vals <- as.integer(substr(loc, cap_start[, 1], cap_start[, 1] + cap_len[, 1] - 1L))
    end_vals <- as.integer(substr(loc, cap_start[, 2], cap_start[, 2] + cap_len[, 2] - 1L))
    parts <- data.table(part_order = seq_along(start_vals), part_start = start_vals, part_end = end_vals)
  } else {
    single_matches <- gregexpr("[0-9]+", loc, perl = TRUE)[[1]]
    if (single_matches[1] != -1L) {
      nums <- as.integer(regmatches(loc, list(single_matches))[[1]])
      parts <- data.table(part_order = seq_along(nums), part_start = nums, part_end = nums)
    }
  }

  if (nrow(parts) == 0L) {
    return(data.table(part_order = numeric(), part_start = integer(), part_end = integer(), part_width = integer(), part_strand = character(), part_crosses_origin = logical()))
  }

  parts[, part_width := ifelse(!is.na(part_end) & !is.na(part_start) & part_end >= part_start, part_end - part_start + 1L, NA_integer_)]
  parts[, part_strand := strand]
  parts[, part_crosses_origin := !is.na(part_end) & !is.na(part_start) & part_end < part_start]

  if (!is.na(genome_bp) && any(parts$part_crosses_origin, na.rm = TRUE)) {
    split_list <- vector("list", nrow(parts))
    for (i in seq_len(nrow(parts))) {
      x <- parts[i]
      if (isTRUE(x$part_crosses_origin)) {
        split_list[[i]] <- data.table(
          part_order = c(x$part_order, x$part_order + 0.5),
          part_start = c(x$part_start, 1L),
          part_end = c(as.integer(genome_bp), x$part_end),
          part_strand = x$part_strand,
          part_crosses_origin = TRUE
        )
      } else {
        split_list[[i]] <- x[, .(part_order, part_start, part_end, part_strand, part_crosses_origin)]
      }
    }
    parts <- rbindlist(split_list, use.names = TRUE, fill = TRUE)
    parts[, part_order := seq_len(.N)]
    parts[, part_width := part_end - part_start + 1L]
  }

  parts[]
}

parse_qualifiers_light <- function(block_lines, keys = QUALIFIER_KEYS) {
  vals <- as.list(rep(NA_character_, length(keys)))
  names(vals) <- keys
  has_translation <- FALSE
  is_pseudo <- FALSE

  current_key <- NULL
  current_collect <- FALSE
  current_value <- character()

  flush_current <- function() {
    if (!is.null(current_key) && current_collect && length(current_value) > 0L && current_key %in% names(vals)) {
      vals[[current_key]] <<- clean_value(current_value)
    }
    current_key <<- NULL
    current_collect <<- FALSE
    current_value <<- character()
  }

  if (length(block_lines) > 1L) {
    for (line in block_lines[-1L]) {
      content <- trimws(substr(line, 22L, nchar(line)))
      if (!nzchar(content)) next

      if (startsWith(content, "/")) {
        flush_current()
        key <- sub("^/([^=[:space:]]+).*", "\\1", content, perl = TRUE)
        if (key %in% c("pseudo", "pseudogene")) is_pseudo <- TRUE
        if (identical(key, "translation")) {
          has_translation <- TRUE
          current_key <- key
          current_collect <- FALSE
          current_value <- character()
          next
        }
        if (key %in% keys) {
          value <- sub(paste0("^/", key, "=?"), "", content, perl = TRUE)
          current_key <- key
          current_collect <- TRUE
          current_value <- value
        } else {
          current_key <- key
          current_collect <- FALSE
          current_value <- character()
        }
      } else {
        if (current_collect) current_value <- c(current_value, content)
      }
    }
  }
  flush_current()

  out <- as.data.table(vals)
  out[, has_translation := has_translation]
  out[, is_pseudo := is_pseudo]
  out[]
}

make_context_flags <- function(product, note, mobile_element_type, regulatory_class) {
  txt <- tolower(paste(product %||% "", note %||% "", mobile_element_type %||% "", regulatory_class %||% ""))
  out <- lapply(CONTEXT_FLAG_PATTERNS, function(pat) grepl(pat, txt, ignore.case = TRUE, perl = TRUE))
  as.data.table(out)
}

parse_feature_block_core <- function(block_lines, genome_id, genome_bp, feature_index) {
  feature_type <- extract_feature_key(block_lines)
  raw_location <- extract_location_from_block(block_lines)
  strand <- location_strand(raw_location)
  parts <- parse_location_parts(raw_location, genome_bp = genome_bp)
  n_parts <- nrow(parts)
  feature_id <- sprintf("%s__F%06d", genome_id, feature_index)

  quals <- parse_qualifiers_light(block_lines)
  flags <- make_context_flags(quals$product, quals$note, quals$mobile_element_type, quals$regulatory_class)

  feature_start_min <- if (n_parts > 0L && any(!is.na(parts$part_start))) min(parts$part_start, na.rm = TRUE) else NA_integer_
  feature_end_max <- if (n_parts > 0L && any(!is.na(parts$part_end))) max(parts$part_end, na.rm = TRUE) else NA_integer_
  feature_width_sum <- if (n_parts > 0L && any(!is.na(parts$part_width))) sum(parts$part_width, na.rm = TRUE) else NA_integer_

  feature_row <- data.table(
    genome_id = genome_id,
    feature_id = feature_id,
    feature_index = feature_index,
    feature_type = feature_type,
    raw_location = raw_location,
    strand = strand,
    feature_start_min = as.integer(feature_start_min),
    feature_end_max = as.integer(feature_end_max),
    feature_width_sum = as.integer(feature_width_sum),
    n_location_parts = as.integer(n_parts),
    is_compound_location = grepl(",", raw_location, fixed = TRUE) || grepl("join|order", raw_location, perl = TRUE),
    is_complement = grepl("complement", raw_location, fixed = TRUE),
    is_join = grepl("join", raw_location, fixed = TRUE),
    is_order = grepl("order", raw_location, fixed = TRUE),
    has_uncertain_boundary = grepl("[<>]", raw_location),
    any_part_crosses_origin = if (n_parts > 0L) any(parts$part_crosses_origin, na.rm = TRUE) else FALSE
  )
  feature_row <- cbind(feature_row, quals, flags)
  feature_row[, block_parse_status := "PASS"]
  feature_row[, block_error_message := NA_character_]
  if (KEEP_RAW_BLOCKS) feature_row[, raw_feature_block := paste(block_lines, collapse = "\n")]

  if (n_parts > 0L) {
    parts[, genome_id := genome_id]
    parts[, feature_id := feature_id]
    parts[, feature_index := feature_index]
    parts[, feature_type := feature_type]
    parts[, strand := strand]
    parts[, raw_location := raw_location]
    setcolorder(parts, c("genome_id", "feature_id", "feature_index", "feature_type", "part_order", "part_start", "part_end", "part_width", "part_strand", "strand", "part_crosses_origin", "raw_location"))
  } else {
    parts <- empty_parts_table()
  }

  list(feature = feature_row, parts = parts)
}

parse_feature_block_safe <- function(block_lines, genome_id, genome_bp, feature_index) {
  tryCatch(
    parse_feature_block_core(block_lines, genome_id, genome_bp, feature_index),
    error = function(e) {
      feature_type <- tryCatch(extract_feature_key(block_lines), error = function(z) NA_character_)
      raw_location <- tryCatch(extract_location_from_block(block_lines), error = function(z) NA_character_)
      feature_id <- sprintf("%s__F%06d", genome_id, feature_index)
      feature_row <- empty_features_table()[1]
      feature_row[, `:=`(
        genome_id = genome_id,
        feature_id = feature_id,
        feature_index = as.integer(feature_index),
        feature_type = feature_type,
        raw_location = raw_location,
        strand = location_strand(raw_location),
        block_parse_status = "ERROR",
        block_error_message = conditionMessage(e)
      )]
      if (KEEP_RAW_BLOCKS) feature_row[, raw_feature_block := paste(block_lines, collapse = "\n")]
      list(feature = feature_row, parts = empty_parts_table())
    }
  )
}

parse_genbank_one_core <- function(row_list) {
  genome_id <- as.character(row_list$genome_id)
  gbk_path <- as.character(row_list$gbk_path)
  message("Parsing GenBank annotations for: ", genome_id)

  gbk_lines <- readLines(gbk_path, warn = FALSE, encoding = "UTF-8")
  metadata <- extract_locus_metadata(gbk_lines)
  genome_bp <- metadata$locus_bp[1]
  feature_lines <- get_features_section(gbk_lines)
  blocks <- split_feature_blocks(feature_lines)

  if (length(blocks) == 0L) {
    features <- empty_features_table()
    parts <- empty_parts_table()
  } else {
    parsed <- vector("list", length(blocks))
    for (i in seq_along(blocks)) {
      parsed[[i]] <- parse_feature_block_safe(blocks[[i]], genome_id, genome_bp, i)
    }
    features <- rbindlist(lapply(parsed, function(z) z$feature), use.names = TRUE, fill = TRUE)
    parts <- rbindlist(lapply(parsed, function(z) z$parts), use.names = TRUE, fill = TRUE)
  }

  if (nrow(features) > 0L) {
    features[, gbk_path := gbk_path]
    features[, locus_name := metadata$locus_name[1]]
    features[, locus_bp := metadata$locus_bp[1]]
    features[, molecule_type := metadata$molecule_type[1]]
    features[, topology := metadata$topology[1]]
    features[, accession := metadata$accession[1]]
    features[, version := metadata$version[1]]
    features[, definition := metadata$definition[1]]
  }

  if (nrow(parts) > 0L) {
    parts[, locus_bp := metadata$locus_bp[1]]
    parts[, topology := metadata$topology[1]]
    parts[, accession := metadata$accession[1]]
    parts[, gbk_path := gbk_path]
  }

  type_counts <- if (nrow(features) > 0L) {
    features[, .N, by = .(genome_id, feature_type)][order(genome_id, feature_type)]
  } else data.table(genome_id = genome_id, feature_type = character(), N = integer())
  setnames(type_counts, "N", "n_features")

  n_block_errors <- if (nrow(features) > 0L) sum(features$block_parse_status == "ERROR", na.rm = TRUE) else 0L
  parse_status <- if (length(blocks) == 0L || nrow(features) == 0L) {
    "ERROR"
  } else if (n_block_errors > 0L) {
    "CHECK_BLOCK_ERRORS"
  } else if (nrow(features) == length(blocks)) {
    "PASS"
  } else {
    "CHECK_COUNT_MISMATCH"
  }

  qc <- data.table(
    genome_id = genome_id,
    gbk_path = gbk_path,
    locus_name = metadata$locus_name[1],
    locus_bp = metadata$locus_bp[1],
    topology = metadata$topology[1],
    accession = metadata$accession[1],
    version = metadata$version[1],
    n_feature_blocks = length(blocks),
    n_features_parsed = nrow(features),
    n_feature_parts = nrow(parts),
    n_features_missing_coordinates = if (nrow(features) > 0L) sum(is.na(features$feature_start_min) | is.na(features$feature_end_max)) else 0L,
    n_block_parse_errors = n_block_errors,
    n_compound_features = if (nrow(features) > 0L) sum(features$is_compound_location, na.rm = TRUE) else 0L,
    n_origin_crossing_features = if (nrow(features) > 0L) sum(features$any_part_crosses_origin, na.rm = TRUE) else 0L,
    n_CDS = if (nrow(features) > 0L) sum(features$feature_type == "CDS", na.rm = TRUE) else 0L,
    n_gene = if (nrow(features) > 0L) sum(features$feature_type == "gene", na.rm = TRUE) else 0L,
    n_RNA = if (nrow(features) > 0L) sum(features$feature_type %in% c("tRNA", "rRNA", "ncRNA", "misc_RNA", "tmRNA"), na.rm = TRUE) else 0L,
    n_repeat_region = if (nrow(features) > 0L) sum(features$feature_type == "repeat_region", na.rm = TRUE) else 0L,
    n_mobile_element = if (nrow(features) > 0L) sum(features$feature_type == "mobile_element", na.rm = TRUE) else 0L,
    n_annotation_phage_like = if (nrow(features) > 0L) sum(features$phage_like, na.rm = TRUE) else 0L,
    n_annotation_mobile_or_recombination = if (nrow(features) > 0L) sum(features$mobile_element | features$recombination, na.rm = TRUE) else 0L,
    parse_status = parse_status,
    fatal_error_message = NA_character_
  )

  list(features = features, parts = parts, type_counts = type_counts, qc = qc)
}

parse_genbank_one_safe <- function(row_list) {
  genome_id <- as.character(row_list$genome_id %||% NA_character_)
  gbk_path <- as.character(row_list$gbk_path %||% NA_character_)
  tryCatch(
    parse_genbank_one_core(row_list),
    error = function(e) {
      msg <- conditionMessage(e)
      data.table::data.table() # force namespace availability inside workers
      list(
        features = empty_features_table(),
        parts = empty_parts_table(),
        type_counts = data.table(genome_id = genome_id, feature_type = character(), n_features = integer()),
        qc = data.table(
          genome_id = genome_id,
          gbk_path = gbk_path,
          locus_name = NA_character_,
          locus_bp = NA_integer_,
          topology = NA_character_,
          accession = NA_character_,
          version = NA_character_,
          n_feature_blocks = NA_integer_,
          n_features_parsed = 0L,
          n_feature_parts = 0L,
          n_features_missing_coordinates = NA_integer_,
          n_block_parse_errors = NA_integer_,
          n_compound_features = NA_integer_,
          n_origin_crossing_features = NA_integer_,
          n_CDS = NA_integer_,
          n_gene = NA_integer_,
          n_RNA = NA_integer_,
          n_repeat_region = NA_integer_,
          n_mobile_element = NA_integer_,
          n_annotation_phage_like = NA_integer_,
          n_annotation_mobile_or_recombination = NA_integer_,
          parse_status = "ERROR",
          fatal_error_message = msg
        )
      )
    }
  )
}

run_parallel_safe <- function(X, FUN, cores = 1L, backend = "auto") {
  if (cores <= 1L || length(X) <= 1L || identical(backend, "serial")) return(lapply(X, FUN))

  if (identical(backend, "auto")) {
    backend <- if (.Platform$OS.type == "unix") "fork" else "psock"
  }

  if (identical(backend, "fork") && .Platform$OS.type == "unix") {
    return(parallel::mclapply(X, FUN, mc.cores = cores, mc.preschedule = FALSE))
  }

  cl <- parallel::makeCluster(cores)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterExport(
    cl,
    varlist = c(
      "%||%", "empty_features_table", "empty_parts_table", "clean_value", "extract_first_regex",
      "extract_locus_metadata", "get_features_section", "is_feature_start_line_vec", "split_feature_blocks",
      "extract_feature_key", "extract_location_from_block", "location_strand", "parse_location_parts",
      "parse_qualifiers_light", "make_context_flags", "parse_feature_block_core", "parse_feature_block_safe",
      "parse_genbank_one_core", "parse_genbank_one_safe", "KEEP_RAW_BLOCKS", "QUALIFIER_KEYS",
      "CONTEXT_FLAG_PATTERNS", "GENIC_FEATURE_TYPES", "CONTEXT_FEATURE_TYPES"
    ),
    envir = environment()
  )
  parallel::clusterEvalQ(cl, { suppressPackageStartupMessages(library(data.table)); NULL })
  parallel::parLapply(cl, X, FUN)
}

write_duckdb_table <- function(db_path, tables) {
  if (!HAS_DUCKDB) return(invisible(FALSE))
  con <- DBI::dbConnect(duckdb::duckdb(), dbdir = db_path, read_only = FALSE)
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)
  DBI::dbExecute(con, "PRAGMA threads=4")
  for (nm in names(tables)) {
    DBI::dbWriteTable(con, nm, as.data.frame(tables[[nm]]), overwrite = TRUE)
  }
  invisible(TRUE)
}

# ---- 5. Parse all genomes ----------------------------------------------------

row_list <- lapply(seq_len(nrow(genome_manifest)), function(i) as.list(genome_manifest[i]))

message("\nStarting Script 02: GenBank feature parsing")
message("Genomes to parse: ", nrow(genome_manifest))
message("Parallel cores: ", PARALLEL_CORES)
message("Parallel backend: ", PARALLEL_BACKEND)
message("Keep raw feature blocks: ", KEEP_RAW_BLOCKS)
message("DuckDB available: ", HAS_DUCKDB)
message("Potato guardrail: annotation context only; no hairpin/function/phage causality claims.\n")

t0 <- Sys.time()
parse_results <- run_parallel_safe(row_list, parse_genbank_one_safe, cores = PARALLEL_CORES, backend = PARALLEL_BACKEND)

# Guard against any unexpected non-list worker result. This is the specific fix for
# the earlier subscript-out-of-bounds failure after mclapply returned errors.
parse_results <- lapply(seq_along(parse_results), function(i) {
  x <- parse_results[[i]]
  genome_id <- as.character(row_list[[i]]$genome_id %||% paste0("row_", i))
  gbk_path <- as.character(row_list[[i]]$gbk_path %||% NA_character_)
  if (inherits(x, "try-error") || !is.list(x) || !all(c("features", "parts", "type_counts", "qc") %in% names(x))) {
    msg <- if (inherits(x, "try-error")) as.character(x) else "Worker returned an unexpected object instead of a parsed result."
    return(list(
      features = empty_features_table(),
      parts = empty_parts_table(),
      type_counts = data.table(genome_id = genome_id, feature_type = character(), n_features = integer()),
      qc = data.table(
        genome_id = genome_id, gbk_path = gbk_path, locus_name = NA_character_, locus_bp = NA_integer_,
        topology = NA_character_, accession = NA_character_, version = NA_character_,
        n_feature_blocks = NA_integer_, n_features_parsed = 0L, n_feature_parts = 0L,
        n_features_missing_coordinates = NA_integer_, n_block_parse_errors = NA_integer_,
        n_compound_features = NA_integer_, n_origin_crossing_features = NA_integer_,
        n_CDS = NA_integer_, n_gene = NA_integer_, n_RNA = NA_integer_, n_repeat_region = NA_integer_,
        n_mobile_element = NA_integer_, n_annotation_phage_like = NA_integer_,
        n_annotation_mobile_or_recombination = NA_integer_, parse_status = "ERROR",
        fatal_error_message = msg
      )
    ))
  }
  x
})

features_all <- rbindlist(lapply(parse_results, function(z) z$features), use.names = TRUE, fill = TRUE)
parts_all <- rbindlist(lapply(parse_results, function(z) z$parts), use.names = TRUE, fill = TRUE)
type_counts <- rbindlist(lapply(parse_results, function(z) z$type_counts), use.names = TRUE, fill = TRUE)
parse_qc <- rbindlist(lapply(parse_results, function(z) z$qc), use.names = TRUE, fill = TRUE)

# Always create the annotation directory and always write QC/errors even if parsing failed.
parse_errors <- rbindlist(list(
  parse_qc[parse_status == "ERROR" | !is.na(fatal_error_message), .(
    genome_id, level = "genome", feature_id = NA_character_, feature_type = NA_character_,
    error_message = fatal_error_message
  )],
  if (nrow(features_all) > 0L && "block_parse_status" %in% names(features_all)) {
    features_all[block_parse_status == "ERROR", .(
      genome_id, level = "feature_block", feature_id, feature_type,
      error_message = block_error_message
    )]
  } else data.table(genome_id = character(), level = character(), feature_id = character(), feature_type = character(), error_message = character())
), use.names = TRUE, fill = TRUE)

if (nrow(features_all) == 0L) {
  fwrite(parse_qc, file.path(ANNOT_DIR, "annotation_parse_qc_summary.csv"))
  fwrite(parse_errors, file.path(ANNOT_DIR, "annotation_parse_errors.csv"))
  stop(
    "No GenBank features were parsed. See annotation_parse_errors.csv. For debugging, rerun with Sys.setenv(ELYP1_PARALLEL_BACKEND='serial', ELYP1_CORES='1').",
    call. = FALSE
  )
}

# ---- 6. Derived annotation flags --------------------------------------------

features_all[, context_class := fifelse(
  phage_like, "phage_like_annotation",
  fifelse(mobile_element | recombination, "mobile_or_recombination_annotation",
          fifelse(regulatory, "regulatory_annotation",
                  fifelse(defense_or_stress, "defense_or_stress_annotation",
                          fifelse(hypothetical, "hypothetical_or_unknown", "other_annotation"))))
)]

features_all[, candidate_occupied_feature_for_intergenic_step := feature_type %in% GENIC_FEATURE_TYPES]
features_all[, candidate_context_feature_for_exploratory_step := feature_type %in% CONTEXT_FEATURE_TYPES]
if (nrow(parts_all) > 0L) {
  parts_all[, candidate_occupied_feature_for_intergenic_step := feature_type %in% GENIC_FEATURE_TYPES]
  parts_all[, candidate_context_feature_for_exploratory_step := feature_type %in% CONTEXT_FEATURE_TYPES]
}

type_counts_wide <- dcast(type_counts, genome_id ~ feature_type, value.var = "n_features", fill = 0)

context_summary <- features_all[, .(
  n_features = .N,
  n_phage_like_annotation = sum(phage_like, na.rm = TRUE),
  n_mobile_element_annotation = sum(mobile_element, na.rm = TRUE),
  n_recombination_annotation = sum(recombination, na.rm = TRUE),
  n_regulatory_annotation = sum(regulatory, na.rm = TRUE),
  n_defense_or_stress_annotation = sum(defense_or_stress, na.rm = TRUE),
  n_hypothetical_annotation = sum(hypothetical, na.rm = TRUE),
  n_candidate_occupied_features = sum(candidate_occupied_feature_for_intergenic_step, na.rm = TRUE)
), by = genome_id][order(genome_id)]

features_compact <- copy(features_all)
if ("raw_feature_block" %in% names(features_compact)) features_compact[, raw_feature_block := NULL]

# ---- 7. Write outputs --------------------------------------------------------

features_file <- file.path(ANNOT_DIR, "genome_features_all.csv")
features_compact_file <- file.path(ANNOT_DIR, "genome_features_compact.csv")
parts_file <- file.path(ANNOT_DIR, "genome_feature_parts_all.csv")
type_counts_file <- file.path(ANNOT_DIR, "genome_feature_type_counts.csv")
type_counts_wide_file <- file.path(ANNOT_DIR, "genome_feature_type_counts_wide.csv")
context_summary_file <- file.path(ANNOT_DIR, "genome_annotation_context_summary.csv")
parse_qc_file <- file.path(ANNOT_DIR, "annotation_parse_qc_summary.csv")
parse_errors_file <- file.path(ANNOT_DIR, "annotation_parse_errors.csv")
rds_file <- file.path(ANNOT_DIR, "elyP1_script02_annotation_bundle.rds")
report_file <- file.path(ANNOT_DIR, "02_annotation_parse_report.md")
duckdb_file <- file.path(ANNOT_DIR, "annotation_tables.duckdb")

fwrite(features_all, features_file)
fwrite(features_compact, features_compact_file)
fwrite(parts_all, parts_file)
fwrite(type_counts, type_counts_file)
fwrite(type_counts_wide, type_counts_wide_file)
fwrite(context_summary, context_summary_file)
fwrite(parse_qc, parse_qc_file)
fwrite(parse_errors, parse_errors_file)

saveRDS(
  list(
    genome_manifest = genome_manifest,
    parse_qc = parse_qc,
    parse_errors = parse_errors,
    type_counts = type_counts,
    type_counts_wide = type_counts_wide,
    context_summary = context_summary,
    features_compact = features_compact,
    parts_all = parts_all,
    settings = list(
      script_name = "02_elyP1_parse_genbank_features.R",
      project_root = PROJECT_ROOT,
      output_root = OUTPUT_ROOT,
      annotation_dir = ANNOT_DIR,
      parallel_cores = PARALLEL_CORES,
      parallel_backend = PARALLEL_BACKEND,
      keep_raw_blocks = KEEP_RAW_BLOCKS,
      run_timestamp = as.character(Sys.time())
    )
  ),
  rds_file
)

if (HAS_DUCKDB) {
  if (file.exists(duckdb_file)) file.remove(duckdb_file)
  write_duckdb_table(
    duckdb_file,
    list(
      genome_manifest = genome_manifest,
      annotation_parse_qc_summary = parse_qc,
      annotation_parse_errors = parse_errors,
      genome_features_all = features_all,
      genome_features_compact = features_compact,
      genome_feature_parts_all = parts_all,
      genome_feature_type_counts = type_counts,
      genome_feature_type_counts_wide = type_counts_wide,
      genome_annotation_context_summary = context_summary
    )
  )
}

elapsed <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
all_pass <- all(parse_qc$parse_status == "PASS")

report_lines <- c(
  "# Ely Paper 1 Script 02 annotation parsing report",
  "",
  paste0("Run timestamp: ", Sys.time()),
  paste0("Project root: `", PROJECT_ROOT, "`"),
  paste0("Output directory: `", ANNOT_DIR, "`"),
  paste0("Parallel cores used: ", PARALLEL_CORES),
  paste0("Parallel backend: ", PARALLEL_BACKEND),
  paste0("Elapsed seconds: ", elapsed),
  paste0("Raw feature blocks retained: ", KEEP_RAW_BLOCKS),
  paste0("DuckDB written: ", HAS_DUCKDB),
  "",
  "## Potato-mode boundary",
  "Script 02 parses annotation features only. It does not define intergenic regions, identify hairpin candidates, infer functional regulatory activity, or make phage-host causal claims.",
  "",
  "## What was fixed in this REDO",
  "The earlier parallel version could return try-error objects from failed workers and then fail with `subscript out of bounds` when extracting `[[\"features\"]]`. This version wraps genome-level and feature-block-level parsing with `tryCatch`, writes an explicit error table, and allows serial debug mode.",
  "",
  "## Parse status",
  paste0("All genomes parse status PASS: **", all_pass, "**"),
  "",
  "## Genome-level summary",
  "",
  paste(capture.output(print(parse_qc)), collapse = "\n"),
  "",
  "## Parse errors",
  if (nrow(parse_errors) == 0L) "No fatal genome-level or feature-block parse errors were recorded." else paste(capture.output(print(parse_errors)), collapse = "\n"),
  "",
  "## Annotation context summary",
  "These are text-derived annotation-context flags only. They are not functional validation.",
  "",
  paste(capture.output(print(context_summary)), collapse = "\n"),
  "",
  "## Main output files",
  paste0("- `", basename(features_file), "`"),
  paste0("- `", basename(features_compact_file), "`"),
  paste0("- `", basename(parts_file), "`"),
  paste0("- `", basename(type_counts_file), "`"),
  paste0("- `", basename(type_counts_wide_file), "`"),
  paste0("- `", basename(context_summary_file), "`"),
  paste0("- `", basename(parse_qc_file), "`"),
  paste0("- `", basename(parse_errors_file), "`"),
  paste0("- `", basename(rds_file), "`"),
  if (HAS_DUCKDB) paste0("- `", basename(duckdb_file), "`") else "- DuckDB output skipped because duckdb/DBI are not installed.",
  "",
  "## Debug mode if needed",
  "If the script still reports errors, run:",
  "",
  "```r",
  "Sys.setenv(ELYP1_PARALLEL_BACKEND = 'serial')",
  "Sys.setenv(ELYP1_CORES = '1')",
  "source('02_elyP1_parse_genbank_features.R')",
  "```",
  "",
  "## Next script",
  "`03_elyP1_define_intergenic_regions.R` should use `genome_feature_parts_all.csv` to define the true intergenic opportunity space."
)
writeLines(report_lines, report_file, useBytes = TRUE)

message("\nScript 02 complete.")
message("Parsed features: ", format(nrow(features_all), big.mark = ","))
message("Parsed feature parts: ", format(nrow(parts_all), big.mark = ","))
message("All parse statuses PASS: ", all_pass)
message("Elapsed seconds: ", elapsed)
message("Features written to: ", features_file)
message("Feature parts written to: ", parts_file)
message("QC written to: ", parse_qc_file)
message("Errors written to: ", parse_errors_file)
if (HAS_DUCKDB) message("DuckDB written to: ", duckdb_file)
message("Report written to: ", report_file)

if (!all_pass) {
  warning(
    "One or more genomes did not parse with full PASS status. Check annotation_parse_errors.csv and 02_annotation_parse_report.md.",
    call. = FALSE
  )
}

invisible(list(
  parse_qc = parse_qc,
  parse_errors = parse_errors,
  type_counts_wide = type_counts_wide,
  context_summary = context_summary,
  features_compact = features_compact,
  parts_all = parts_all
))
