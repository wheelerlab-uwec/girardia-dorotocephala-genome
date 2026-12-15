# Exploratory analyses (2025)

Early, interactive work from before the Snakemake workflow existed (Sep–Dec 2025): a notebook of assembly trials, NanoPlot/Filtlong QC of a read subsample, a MultiQC report and a test BUSCO run, plus two small scripts for assembly statistics. None of it is used by the workflow or reported in the paper; it is kept for the record. The published results come from `snakemake/`.

Also here:
- `reads/`: the 2025 scripts that combined the two flow cells' reads and drew a test subsample.
- `ploidy_check/`: a one-off allele-frequency check (bcftools at SNP sites, 2026) meant to test ploidy and pool mixture. It was inconclusive because nanopore errors could not be told apart from real variants, and it is not reported in the paper.
