# Recurrent intergenic repeats define a hairpin-compatible candidate architecture layer in *Caulobacter* genomes

This repository/package contains the final analysis scripts and summary outputs for the manuscript.

## Contents

- `scripts/` — final R scripts used for the intergenic repeat, hairpin-compatible structure, gene-boundary, GANTC/U-tract, cross-genome QC, null-model, and sensitivity analyses.
- `outputs/` — summary CSV outputs used in manuscript tables and figures.
- `figures/` — final vector figure package.
- `manuscript/` — final manuscript files.
- `metadata/` — Zenodo/GitHub metadata templates.

## Analysis order

Run the scripts in numeric order:

1. `00_elyP1_project_confog.R`
2. `01_elyP1_validate_genome_inputs_REDO_parallel_duckdb.R`
3. `02_elyP1_parse_genbank_features_REDO_safe_parallel_duckdb.R`
4. `03_elyP1_define_intergenic_regions_REDO3_fasta_path_and_typefix.R`
5. `04_elyP1_self_blast_intergenic_repeats_REDO4_primary_within_genome.R`
6. `05_elyP1_scan_repeat_hairpin_candidates_REDO3_family_id_fix.R`
7. `06_elyP1_filter_rank_hairpin_repeat_candidates_REDO1_no_prespecified_what_why.R`
8. `07_elyP1_cross_genome_conservation_alignment_REDO1_POTATO_SAFE_MSA_fix.R`
9. `07b_elyP1_conservation_alignment_figures_REDO10_reviewed_layout_fix.R`
10. `08_elyP1_annotate_genomic_context.R`
11. `08b_elyP1_context_proximity_narrowing.R`
12. `09_elyP1_structure_context_prioritization_REDO1_report_fix.R`
13. Review-response analyses: `10a` through `12`, if rerunning calibration and sensitivity outputs.

## Key output files

- `observed_vs_dinucleotide_null_calibration.csv`
- `observed_vs_proximity_null_calibration.csv`
- `known_element_recovery_by_class_and_window.csv`
- `utract_summary_by_available_tier.csv`
- `blast_threshold_sensitivity_summary.csv`
- `hairpin_filter_sensitivity_summary.csv`
- `proximity_window_sensitivity_summary.csv`
- `family_quality_weight_rank_stability_summary.csv`
- `synteny_context_qc_class_summary.csv`
- `family_synteny_context_consistency_summary.csv`

## Notes

The current calibration is a dinucleotide-preserving repeated-seed composition baseline and should not be described as DUST-masked BLAST calibration. External ncRNA/TSS/Rfam resources were not included in the primary analysis; GANTC results are genome-derived motif-context outputs.
