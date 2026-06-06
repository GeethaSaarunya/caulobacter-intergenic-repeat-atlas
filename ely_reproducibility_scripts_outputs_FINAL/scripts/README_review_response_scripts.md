# Ely Paper 1 reviewer-response analysis scripts

These scripts extend the current 00-09 pipeline without mock data. They are designed to be copied into the Ely project root and run after the existing pipeline has created `outputs_elyP1_paper1_thesis/`.

## Potato-to-script map

| Reviewer potato | Script | Output for manuscript |
|---|---|---|
| High-GC recurrence/hairpin/proximity may be background | `10a_elyP1_compositional_null_dinucleotide_shuffle_selfblast.R` | Observed-vs-dinucleotide-shuffle enrichment/FDR table; Fig6A |
| Boundary proximity may occur by chance in short intergenic regions | `10b_elyP1_proximity_null_length_strand_matched.R` | Observed-vs-random-placement proximity enrichment; Fig6B |
| Atlas does not recover known Caulobacter elements | `10c_elyP1_known_element_recovery_benchmark.R` | Known annotation recovery table/heatmap; Fig7 |
| Hairpin filters are heuristic; high-confidence wording is risky | `10d_elyP1_structural_benchmark_utract_optional_rnafold.R` | U-tract support and optional RNAfold MFE Z-scores; Fig9 |
| Final candidate/rank stability not assessed | `10e_elyP1_parameter_sensitivity_stability.R` | Jaccard, persistence, and rank-stability tables; Fig8A/B |
| Cross-genome support should be QC, not validation | `10f_elyP1_cross_genome_synteny_consistency_qc.R` | Synteny/context consistency QC; Fig10 |
| Need manuscript-ready figures from real outputs | `11_elyP1_review_response_manuscript_figures.R` | PNG/PDF figures and figure manifest |
| Need text/table snippets to fill manuscript | `12_elyP1_make_review_response_tables_and_text_snippets.R` | Results snippets and supplement table manifest |

## How to run

From the Ely project root:

```r
setwd("~/Desktop/Ely")
Sys.setenv(ELYP1_REVIEW_SCRIPT_DIR = "~/Desktop/Ely/elyP1_added_review_scripts")
source("elyP1_added_review_scripts/10_to_12_RUN_REVIEW_RESPONSE_ANALYSES.R")
```

For quick testing, reduce null replicates:

```r
Sys.setenv(ELYP1_NULL_N_REPS = "10")
Sys.setenv(ELYP1_PROX_NULL_N_PERM = "1000")
```

For final manuscript analysis, use at least:

```r
Sys.setenv(ELYP1_NULL_N_REPS = "100")
Sys.setenv(ELYP1_PROX_NULL_N_PERM = "10000")
```

## External known annotation files for Script 10C

Put real files here:

`data/external/caulobacter_known_annotations/`

Accepted file types: `.csv`, `.tsv`, `.txt`, `.bed`.

Use columns such as:

- `genome_id` or `seqid` or `chrom`
- `start`, `end`
- `strand`
- `annotation_class` such as `Schrader_2014_ncRNA`, `Zhou_2015_TSS`, `Rfam`, `Term_seq`, `known_sRNA`
- `element_id` or `name`
- `source`

Script 10C derives GANTC motifs directly from available FASTA files, but it cannot invent published sRNA/TSS/Rfam catalogs. Add those files before making the recovery claim.

## No-mockup rule

Script 11 skips figures when upstream real analysis tables are missing. It does not draw placeholder figures.

## REDO3 notes

Scripts 10E and 10F were replaced with REDO3 versions.

- 10E REDO3 fixes BLAST sensitivity by using `align_bp` and the parsed `q_intergenic_id/s_intergenic_id` schema from Script04.
- 10F REDO3 fixes context mapping by preferring `q_intergenic_id/s_intergenic_id` instead of `qseqid/sseqid`.


## REDO4 note

Scripts 10E and 10F have been updated.

- 10E REDO4 fixes the family-quality rank-stability crash caused by using `data.table::fifelse()` with a scalar test and a vector yes-branch while normalizing `max_partner_genomes`.
- 10F REDO4 keeps the REDO3 intergenic-ID context-join fix and replaces nested `fifelse()` QC-class assignment with explicit vector indexing.


## REDO6 update

10F was updated to avoid data.table `DT[!both_context_present]` scoping errors by assigning synteny QC classes from explicit logical vectors.
