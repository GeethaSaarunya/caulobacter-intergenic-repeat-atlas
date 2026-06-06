# 10F REDO7 — vector-safe percentage fix

This version keeps the REDO6 key-mapping and data.table-safe QC-class assignment, and fixes the percentage helper.

## Why REDO7 exists

`synteny_context_qc_class_summary.csv` in REDO6 could show the first class percentage recycled across every row because the helper used `ifelse()` with a scalar denominator test and a vector numerator. REDO7 replaces that with a vector-safe `pct()` helper.

## Run

```r
setwd("~/Desktop/Ely")
source("10f_elyP1_cross_genome_synteny_consistency_qc.R")
```

Expected key mapping should remain `q_intergenic_id / s_intergenic_id` with 100% context recovery in the current Ely outputs.

Claim boundary remains: flanking-context/synteny-proxy QC only; not functional or phylogeny-calibrated validation.
