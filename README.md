# Recurrent intergenic repeats define a hairpin-compatible candidate architecture layer in *Caulobacter* genomes

Supporting materials for manuscript **MGEN-D-26-00424R1**.

## Version 2 supporting materials

Release identifier: **v2.0.0**. Prepared 14 November 2026.

The complete supporting-materials bundle is the named release asset
`Caulobacter_Atlas_v2.0.0.zip` on the [version 2 release page](https://github.com/GeethaSaarunya/caulobacter-intergenic-repeat-atlas/releases/tag/v2.0.0).
The release page and asset become accessible when the author publishes the release.
GitHub's automatically generated “Source code” archives contain only tracked
repository files; use the named asset for the expanded supplementary materials.

The existing `ely_reproducibility_scripts_outputs_FINAL/` directory is an earlier
manuscript snapshot retained for provenance. Its historical name does not mean it
contains all revised analyses. A Figshare access link remains pending.

## Existing files

- [Earlier analysis scripts](ely_reproducibility_scripts_outputs_FINAL/scripts/)
- [Earlier summary outputs](ely_reproducibility_scripts_outputs_FINAL/outputs/)
- [Earlier figures](ely_reproducibility_scripts_outputs_FINAL/figures/)
- [Earlier manuscript files](ely_reproducibility_scripts_outputs_FINAL/manuscript/)
- [Earlier metadata](ely_reproducibility_scripts_outputs_FINAL/metadata/)

These files are retained for provenance. Their READMEs and manuscript text
describe that snapshot and may differ from the revised manuscript.

## Revised manuscript materials

The prepared revision package contains:

1. Analysis scripts and packaged inputs, including the later component,
   direct-sequence, alignment, context, background and motif assessments.
2. Main tables and supplementary Tables S1–S14, the primary 476-region catalogue,
   the separate 634-region sensitivity set, and primary-region and window FASTA files.
3. Alignment records and supporting audit tables.
4. Figures and their source data and reconstruction code.
5. File inventories, source mappings, checksums and verification notes.

The primary catalogue remains **476 regions**. The **634-region** set represents
an alternative window-selection policy and does not replace the primary set.

The revised study includes **Rfam/Infernal annotation** and mappings of historical
CIR loci and published regulatory RNAs. The previous README statement that Rfam
resources were not included described the earlier analysis and must not be
applied to the revised study.

## Interpretation and verification

The revised background comparison uses 999 dinucleotide-preserving randomized
catalogues within the retained recurrent-region universe. It is a conditional
sequence-background comparison, not a complete rerun of recurrence discovery.
Its Monte Carlo values do not estimate locus-level false-discovery rates or
account for shared ancestry. GANTC counts measure motif occurrence, not
methylation, and U-tract context does not establish transcription termination.

Packaging checks confirm file integrity and agreement of key catalogue counts.
They do not constitute a new end-to-end analytical rerun. Some recovered
standalone script variants have not been conclusively linked to the original
executed runs; these remain historical alternatives rather than verified
production versions. External software, reference databases and all upstream
genome-processing inputs are not bundled as a complete execution environment.

## Versioning

Version 2 consolidates the recovered revised-manuscript supporting materials.
It does not redefine scientific results or certify a new end-to-end rerun.
The release tag identifies the repository commit; the named ZIP asset contains
separately attached supporting materials, with a complete SHA-256 manifest inside.
Earlier repository files and releases should be retained.

Inside the ZIP, begin with `START_HERE.txt`. The five numbered directories retain
original package layouts. Their historical README and status statements are
source records, not current release-status assertions. See `05_Documentation/REVIEW_GAPS.txt`
for unresolved script provenance and environment requirements.

Figshare remains the journal-requested supplementary deposit. Add its verified
access link to this README and the manuscript only after it is assigned.
