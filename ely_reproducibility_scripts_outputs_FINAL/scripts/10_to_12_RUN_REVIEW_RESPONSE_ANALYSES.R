# ==============================================================================
# Ely Paper 1 / Caulobacter repeat atlas
# Master runner for reviewer-response analyses: Scripts 10A-12
# ------------------------------------------------------------------------------
# Run from project root after Scripts 00-09 have completed.
# This runner does not create mock data. Each child script stops or skips figures
# when required real upstream data are missing.
# ==============================================================================
scripts <- c(
  "10a_elyP1_compositional_null_dinucleotide_shuffle_selfblast.R",
  "10b_elyP1_proximity_null_length_strand_matched.R",
  "10c_elyP1_known_element_recovery_benchmark.R",
  "10d_elyP1_structural_benchmark_utract_optional_rnafold.R",
  "10e_elyP1_parameter_sensitivity_stability.R",
  "10f_elyP1_cross_genome_synteny_consistency_qc.R",
  "11_elyP1_review_response_manuscript_figures.R",
  "12_elyP1_make_review_response_tables_and_text_snippets.R"
)

script_dir <- Sys.getenv("ELYP1_REVIEW_SCRIPT_DIR", unset = getwd())
if (!all(file.exists(file.path(script_dir, scripts)))) {
  alt <- file.path(getwd(), "elyP1_added_review_scripts")
  if (all(file.exists(file.path(alt, scripts)))) script_dir <- alt
}

status <- data.frame(script = scripts, path = file.path(script_dir, scripts), started = NA, finished = NA, status = NA, message = NA)
for (i in seq_along(scripts)) {
  path <- status$path[i]
  status$started[i] <- as.character(Sys.time())
  if (!file.exists(path)) {
    status$status[i] <- "missing_script"
    status$message[i] <- path
    next
  }
  cat("\n--- Running ", scripts[i], " ---\n", sep = "")
  res <- tryCatch({ source(path, local = new.env(parent = globalenv())); "complete" }, error = function(e) e)
  status$finished[i] <- as.character(Sys.time())
  if (inherits(res, "error")) {
    status$status[i] <- "error"
    status$message[i] <- conditionMessage(res)
    print(res)
    # Continue to later scripts; figure/text scripts will report missing outputs.
  } else {
    status$status[i] <- "complete"
    status$message[i] <- ""
  }
}

out_root <- file.path(getwd(), "outputs_elyP1_paper1_thesis", "12_review_response_tables_text", "tables")
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)
write.csv(status, file.path(out_root, "review_response_master_run_status.csv"), row.names = FALSE)
print(status)
