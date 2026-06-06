# ==============================================================================
# Ely Paper 1 thesis: Conserved Intergenic Hairpin-Forming Structures in Caulobacter
# Script 00: Project configuration, manifest, and Potato-mode guardrails
# File name requested: 00_elyP1_project_confog.R
# ------------------------------------------------------------------------------
# Purpose:
#   This script creates the project backbone for Ely Paper 1.
#   It locks down:
#     1. the working directory
#     2. expected FASTA and GenBank inputs
#     3. output folders
#     4. genome manifest
#     5. manuscript claim guardrails
#     6. script spine for the full analysis
#
# Potato-mode rule:
#   Keep Script 00 boring and auditable.
#   This script does NOT define intergenic regions, scan hairpins, cluster motifs,
#   or make phage-host causal claims. It only creates the reproducible structure
#   that all later scripts will use.
# ==============================================================================

# ---- 0. Working directory ----------------------------------------------------

# User-specified project directory.
# Keep this as the single source of truth for the project root.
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

library(data.table)

# ---- 2. Project paths --------------------------------------------------------

# This script accepts two common layouts:
#
# Layout A: raw files directly in ~/Desktop/Ely
#   ~/Desktop/Ely/NA1000.fasta
#   ~/Desktop/Ely/NA1000.gbk
#
# Layout B: raw files organized into data/raw folders
#   ~/Desktop/Ely/data/raw/fasta/NA1000.fasta
#   ~/Desktop/Ely/data/raw/gbk/NA1000.gbk

FASTA_DIR_CANDIDATES <- c(
  file.path(PROJECT_ROOT, "data", "raw", "fasta"),
  file.path(PROJECT_ROOT, "data", "raw"),
  PROJECT_ROOT
)

GBK_DIR_CANDIDATES <- c(
  file.path(PROJECT_ROOT, "data", "raw", "gbk"),
  file.path(PROJECT_ROOT, "data", "raw"),
  PROJECT_ROOT
)

OUTPUT_ROOT <- file.path(PROJECT_ROOT, "outputs_elyP1_paper1_thesis")
CONFIG_DIR  <- file.path(OUTPUT_ROOT, "00_run_config")
LOG_DIR     <- file.path(OUTPUT_ROOT, "logs")

# ---- 3. Helper functions -----------------------------------------------------

make_dir <- function(path) {
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }
  normalizePath(path, winslash = "/", mustWork = TRUE)
}

find_first_existing_file <- function(filename, candidate_dirs) {
  candidate_paths <- file.path(candidate_dirs, filename)
  existing <- candidate_paths[file.exists(candidate_paths)]
  if (length(existing) == 0) return(NA_character_)
  normalizePath(existing[[1]], winslash = "/", mustWork = TRUE)
}

stamp <- function() {
  format(Sys.time(), "%Y%m%d_%H%M%S")
}

write_text <- function(lines, path) {
  writeLines(lines, con = path, useBytes = TRUE)
  normalizePath(path, winslash = "/", mustWork = TRUE)
}

# ---- 4. Create output directories -------------------------------------------

make_dir(OUTPUT_ROOT)
make_dir(CONFIG_DIR)
make_dir(LOG_DIR)

future_dirs <- c(
  "01_genome_qc",
  "02_annotations",
  "03_intergenic_regions",
  "04_hairpin_candidates",
  "05_hairpin_filtering",
  "06_hairpin_clustering",
  "07_conservation",
  "08_genomic_context",
  "09_phage_host_exploratory",
  "10_tables_figures",
  "99_reproducibility"
)

future_output_paths <- file.path(OUTPUT_ROOT, future_dirs)
invisible(lapply(future_output_paths, make_dir))

# ---- 5. Paper 1 manuscript positioning --------------------------------------

# These files are deliberately written at the start of the pipeline so later
# scripts do not drift into overclaiming.

manuscript_positioning <- data.table(
  field = c(
    "paper_id",
    "working_title_primary",
    "working_title_safer",
    "one_sentence_thesis",
    "primary_claim_level",
    "exploratory_bridge",
    "not_the_claim"
  ),
  value = c(
    "Ely Paper 1 / Paper 1_thesis",
    "Conserved Intergenic Hairpin-Forming Motifs Reveal a Candidate Noncoding Genome-Architecture Layer in Caulobacter",
    "Conserved Intergenic Hairpin-Forming Structures in the Genus Caulobacter",
    "In Caulobacter, repeated intergenic regions contain conserved candidate hairpin-forming motifs whose structural features, genomic context, and cross-genome conservation suggest a noncoding architecture layer associated with regulatory context and recombination-associated genome plasticity.",
    "candidate conserved intergenic hairpin-forming motifs and genomic context",
    "possible future relevance to phage-host biology, prophage-adjacent architecture, and microbial genome-plasticity studies",
    "direct proof that hairpins initiate recombination, regulate genes in vivo, mediate phage-host interactions, or explain gut microbiome disease"
  )
)

analysis_guardrails <- data.table(
  guardrail_id = sprintf("G%02d", 1:10),
  category = c(
    "language",
    "object_definition",
    "causality",
    "function",
    "conservation",
    "microbiome_bridge",
    "phage_host_bridge",
    "method_language",
    "reviewer_safety",
    "paper_boundary"
  ),
  use_this_language = c(
    "candidate; hairpin-forming; associated with; genomic context; conserved structural motif",
    "intergenic region -> hairpin candidate -> filtered candidate -> candidate family -> conserved family",
    "associated with recombination-associated neighborhoods or genome-plasticity context",
    "candidate regulatory, terminator-like, or noncoding architecture context",
    "conserved across selected Caulobacter genomes, with sensitivity to filtering thresholds",
    "model-system foundation for future strain-resolved microbial genome-architecture work",
    "exploratory proximity to mobile-element, recombination, prophage-like, or defense-associated annotations",
    "sequence-pattern clustering workflow; unsupervised candidate-family detection",
    "results generate testable hypotheses requiring experimental validation",
    "Paper 1 is a Caulobacter genome-architecture foundation paper"
  ),
  avoid_this_language = c(
    "functional hairpins; proven regulatory elements; microbiome disease mechanism",
    "repeat = intergenic region = hairpin",
    "hairpins initiate recombination",
    "these motifs regulate transcription in vivo",
    "phylogenetic conservation proves function",
    "Caulobacter explains IBD or gut microbiome disease",
    "these motifs mediate phage-host interactions",
    "AI discovers biological truth",
    "validated mechanism",
    "Paper 1 is a phage-host causal paper or IBD microbiome paper"
  )
)

analysis_domains <- data.table(
  domain_order = 1:7,
  domain = c(
    "genome_qc",
    "annotation_parsing",
    "intergenic_definition",
    "hairpin_candidate_detection",
    "candidate_filtering_and_sensitivity",
    "conservation_and_clustering",
    "genomic_context_and_exploratory_phage_host_bridge"
  ),
  reviewer_question_answered = c(
    "Which genomes were used and are the inputs auditable?",
    "Which genomic features define occupied regions and local context?",
    "What exactly counts as an intergenic region?",
    "What exactly counts as a hairpin-forming candidate?",
    "Are findings robust to permissive versus stringent definitions?",
    "Which candidate motif families recur across genomes and how are they grouped?",
    "Where do conserved candidates sit relative to regulatory, recombination, mobile-element, or prophage-like annotations?"
  ),
  main_paper_role = c(
    "Table 1 / Methods",
    "Methods / Supplement",
    "Methods / Result 1",
    "Result 2",
    "Sensitivity / Supplement",
    "Main result / conservation figure",
    "Context result / cautious discussion bridge"
  )
)

# ---- 6. Full script spine ----------------------------------------------------

script_spine <- data.table(
  script_order = c("00", "01", "02", "03", "04", "05", "06", "07", "08", "09", "10", "99"),
  script_name = c(
    "00_elyP1_project_confog.R",
    "01_elyP1_validate_genome_inputs.R",
    "02_elyP1_parse_genbank_features.R",
    "03_elyP1_define_intergenic_regions.R",
    "04_elyP1_scan_intergenic_hairpin_candidates.R",
    "05_elyP1_filter_hairpin_candidates.R",
    "06_elyP1_cluster_hairpin_candidates.R",
    "07_elyP1_assess_conservation_across_genomes.R",
    "08_elyP1_annotate_hairpin_genomic_context.R",
    "09_elyP1_phage_host_context_exploratory.R",
    "10_elyP1_make_tables_and_figures.R",
    "99_elyP1_session_info_and_reproducibility.R"
  ),
  purpose = c(
    "Create project manifest, output folders, and claim/guardrail registry.",
    "Validate FASTA/GBK inputs, genome lengths, accessions, and annotation counts.",
    "Parse GenBank features into a clean annotation table.",
    "Define true intergenic regions from merged genic intervals.",
    "Scan intergenic sequences for hairpin-forming inverted-repeat candidates.",
    "Create permissive and stringent candidate sets with sensitivity summaries.",
    "Cluster candidate sequences into motif families using defensible sequence distance.",
    "Assess cross-genome conservation and build presence/absence matrices.",
    "Annotate flanking genes and regulatory/recombination/mobile-element context.",
    "Run explicitly exploratory phage/mobile-element/prophage-adjacent context analyses.",
    "Render final manuscript tables and figures from frozen intermediate outputs.",
    "Capture package versions, checksums, and final reproducibility report."
  ),
  claim_boundary = c(
    "No biology; locks the project logic.",
    "Input audit only; no motif claims.",
    "Annotation availability, not functional proof.",
    "Intergenic opportunity space, not repeats or hairpins yet.",
    "Candidate structure detection, not in vivo structure proof.",
    "Robustness of candidate definitions, not validation.",
    "Sequence/structure similarity groups, not functional families.",
    "Conservation patterns, not causality.",
    "Genomic context, not proven function.",
    "Hypothesis-generating phage-host bridge only.",
    "Visualization only; no recalculation.",
    "Reproducibility only."
  )
)

# ---- 7. Genome manifest ------------------------------------------------------

# Keep this simple and auditable. Script 01 will parse the FASTA/GBK files and
# verify genome length, accession/version, feature counts, and sequence matching.

genome_manifest <- data.table(
  genome_id = c("NA1000", "FWC26", "Segnis", "CB2A", "CB2", "CB13b1a"),
  organism_group = "Caulobacter",
  strain_label = c("NA1000", "FWC26", "Segnis", "CB2A", "CB2", "CB13b1a"),
  fasta_filename = c(
    "NA1000.fasta",
    "FWC26.fasta",
    "Segnis.fasta",
    "CB2A.fasta",
    "CB2.fasta",
    "CB13b1a.fasta"
  ),
  gbk_filename = c(
    "NA1000.gbk",
    "FWC26.gbk",
    "Segnis.gbk",
    "CB2A.gbk",
    "CB2.gbk",
    "CB13b1a.gbk"
  ),
  include_in_paper1 = TRUE,
  notes = "Initial Ely Paper 1 thesis genome set"
)

genome_manifest[, fasta_path := vapply(
  fasta_filename,
  find_first_existing_file,
  character(1),
  candidate_dirs = FASTA_DIR_CANDIDATES
)]

genome_manifest[, gbk_path := vapply(
  gbk_filename,
  find_first_existing_file,
  character(1),
  candidate_dirs = GBK_DIR_CANDIDATES
)]

genome_manifest[, fasta_exists := !is.na(fasta_path) & file.exists(fasta_path)]
genome_manifest[, gbk_exists   := !is.na(gbk_path)   & file.exists(gbk_path)]
genome_manifest[, input_complete := fasta_exists & gbk_exists]

genome_manifest[, fasta_size_bytes := fifelse(
  fasta_exists,
  as.numeric(file.info(fasta_path)$size),
  NA_real_
)]

genome_manifest[, gbk_size_bytes := fifelse(
  gbk_exists,
  as.numeric(file.info(gbk_path)$size),
  NA_real_
)]

# ---- 8. Write outputs --------------------------------------------------------

manifest_file      <- file.path(CONFIG_DIR, "genome_manifest.csv")
positioning_file   <- file.path(CONFIG_DIR, "paper1_manuscript_positioning.csv")
guardrails_file    <- file.path(CONFIG_DIR, "paper1_analysis_guardrails.csv")
domains_file       <- file.path(CONFIG_DIR, "paper1_analysis_domains.csv")
script_spine_file  <- file.path(CONFIG_DIR, "paper1_script_spine.csv")
claim_language_file <- file.path(CONFIG_DIR, "paper1_claim_language.md")

fwrite(genome_manifest, manifest_file)
fwrite(manuscript_positioning, positioning_file)
fwrite(analysis_guardrails, guardrails_file)
fwrite(analysis_domains, domains_file)
fwrite(script_spine, script_spine_file)

claim_lines <- c(
  "# Ely Paper 1 claim-language registry",
  "",
  "## Safe governing sentence",
  manuscript_positioning[field == "one_sentence_thesis", value],
  "",
  "## Words/phrases to use",
  paste0("- ", analysis_guardrails$use_this_language),
  "",
  "## Words/claims to avoid",
  paste0("- ", analysis_guardrails$avoid_this_language),
  "",
  "## Potato rule",
  "Paper 1 is a Caulobacter genome-architecture foundation paper. The phage-host and microbiome links are exploratory bridges for future work, not primary claims. Do not let later scripts turn candidate structural motifs into proven biological mechanisms."
)

write_text(claim_lines, claim_language_file)

run_metadata <- data.table(
  field = c(
    "script_name",
    "analysis_name",
    "project_root",
    "output_root",
    "run_timestamp",
    "manifest_file",
    "positioning_file",
    "guardrails_file",
    "domains_file",
    "script_spine_file",
    "claim_language_file",
    "r_version",
    "platform",
    "n_genomes_expected",
    "n_genomes_with_fasta",
    "n_genomes_with_gbk",
    "n_genomes_complete"
  ),
  value = c(
    "00_elyP1_project_confog.R",
    "Ely Paper 1 thesis: conserved intergenic hairpin-forming structures in Caulobacter",
    PROJECT_ROOT,
    normalizePath(OUTPUT_ROOT, winslash = "/", mustWork = TRUE),
    as.character(Sys.time()),
    normalizePath(manifest_file, winslash = "/", mustWork = TRUE),
    normalizePath(positioning_file, winslash = "/", mustWork = TRUE),
    normalizePath(guardrails_file, winslash = "/", mustWork = TRUE),
    normalizePath(domains_file, winslash = "/", mustWork = TRUE),
    normalizePath(script_spine_file, winslash = "/", mustWork = TRUE),
    normalizePath(claim_language_file, winslash = "/", mustWork = TRUE),
    paste(R.version$major, R.version$minor, sep = "."),
    R.version$platform,
    nrow(genome_manifest),
    sum(genome_manifest$fasta_exists),
    sum(genome_manifest$gbk_exists),
    sum(genome_manifest$input_complete)
  )
)

metadata_file <- file.path(CONFIG_DIR, "run_metadata.csv")
fwrite(run_metadata, metadata_file)

config <- list(
  project_root = PROJECT_ROOT,
  output_root = normalizePath(OUTPUT_ROOT, winslash = "/", mustWork = TRUE),
  config_dir = normalizePath(CONFIG_DIR, winslash = "/", mustWork = TRUE),
  log_dir = normalizePath(LOG_DIR, winslash = "/", mustWork = TRUE),
  genome_manifest_file = normalizePath(manifest_file, winslash = "/", mustWork = TRUE),
  run_metadata_file = normalizePath(metadata_file, winslash = "/", mustWork = TRUE),
  positioning_file = normalizePath(positioning_file, winslash = "/", mustWork = TRUE),
  guardrails_file = normalizePath(guardrails_file, winslash = "/", mustWork = TRUE),
  domains_file = normalizePath(domains_file, winslash = "/", mustWork = TRUE),
  script_spine_file = normalizePath(script_spine_file, winslash = "/", mustWork = TRUE),
  claim_language_file = normalizePath(claim_language_file, winslash = "/", mustWork = TRUE),
  future_output_dirs = setNames(
    normalizePath(future_output_paths, winslash = "/", mustWork = TRUE),
    future_dirs
  )
)

config_rds <- file.path(CONFIG_DIR, "elyP1_config.rds")
saveRDS(config, config_rds)

# ---- 9. Stop if required input files are missing ----------------------------

if (any(!genome_manifest$input_complete)) {
  missing_inputs <- genome_manifest[!input_complete, .(
    genome_id,
    fasta_filename,
    fasta_exists,
    gbk_filename,
    gbk_exists
  )]

  missing_file <- file.path(CONFIG_DIR, "missing_inputs.csv")
  fwrite(missing_inputs, missing_file)

  message("\nInput check failed. Missing FASTA and/or GenBank files were found.")
  message("Wrote missing-input report to: ", missing_file)
  print(missing_inputs)

  stop(
    "Script 00 stopped because one or more genome inputs are missing. ",
    "Place the FASTA/GBK files in ~/Desktop/Ely or in data/raw/fasta and data/raw/gbk before continuing.",
    call. = FALSE
  )
}

# ---- 10. Session information -------------------------------------------------

session_file <- file.path(
  LOG_DIR,
  paste0("session_info_00_elyP1_project_confog_", stamp(), ".txt")
)

sink(session_file)
cat("Session info for 00_elyP1_project_confog.R\n")
cat("Generated:", as.character(Sys.time()), "\n\n")
print(sessionInfo())
sink()

# ---- 11. Console summary -----------------------------------------------------

message("\nScript 00 complete: Ely Paper 1 project configuration created.")
message("Project root:    ", PROJECT_ROOT)
message("Output root:     ", normalizePath(OUTPUT_ROOT, winslash = "/", mustWork = TRUE))
message("Genome manifest: ", normalizePath(manifest_file, winslash = "/", mustWork = TRUE))
message("Run metadata:    ", normalizePath(metadata_file, winslash = "/", mustWork = TRUE))
message("Guardrails:      ", normalizePath(guardrails_file, winslash = "/", mustWork = TRUE))
message("Script spine:    ", normalizePath(script_spine_file, winslash = "/", mustWork = TRUE))
message("Claim language:  ", normalizePath(claim_language_file, winslash = "/", mustWork = TRUE))
message("Config RDS:      ", normalizePath(config_rds, winslash = "/", mustWork = TRUE))
message("Session info:    ", normalizePath(session_file, winslash = "/", mustWork = TRUE))

print(genome_manifest[, .(
  genome_id,
  fasta_filename,
  fasta_exists,
  gbk_filename,
  gbk_exists,
  input_complete
)])

message("\nNext script: 01_elyP1_validate_genome_inputs.R")
