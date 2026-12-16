# girardia-dorotocephala-genome
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25248944.svg)](https://doi.org/10.5281/zenodo.25248944)

Genome assembly and annotation of the planarian *Girardia dorotocephala* (clonal line MA-C2), from Oxford Nanopore reads, with RNA-seq evidence for gene prediction.

<p align="center">
  <img src="images/girardia_dorotocephala.jpg" alt="Head of a Girardia dorotocephala planarian under a microscope, showing two eyespots, pointed auricles and the branched gut" width="480">
  <br>
  <em>Girardia dorotocephala</em>, clonal line MA-C2. Photo: Sophie Willett (CC0).
</p>

## Status
- Nuclear assembly: 1.47 Gb, 21,035 contigs, N50 131.7 kb. Submitted as WGS JCFHDI000000000.
- Annotation: 21,116 protein-coding genes and 2,245 tRNA genes. Added to the WGS submission on 2026-10-29.
- Mitochondrial genome: 22,455 bp, GenBank QB207629.
- Manuscript: submitted to GigaByte as a Data Release (December 2026). Methods notes: [METHODS.md](METHODS.md).

## Workflow
Everything runs from `snakemake/` with Snakemake on the BOSE Slurm cluster:

```
cd snakemake
snakemake --profile executor/            # everything in rule all
snakemake --profile executor/ results/annotation/ncbi/Gdor.sqn   # one target
```

| Rules | Does |
|---|---|
| `Snakefile` | read QC and filtering, Flye, Racon, Medaka, purge_dups, BUSCO, reports |
| `rules/mito.smk` | mitochondrial genome assembly, annotation and `.sqn` |
| `rules/annotation.smk` | repeats (RepeatModeler, RepeatMasker), RNA-seq download and STAR alignment |
| `rules/annotation_genes.smk` | BRAKER3, BUSCO and OMArk on the proteins, eggNOG-mapper, InterProScan |
| `rules/annotation_ncbi.smk` | product names, tRNAscan-SE, locus tags, `table2asn` |

Databases (OrthoDB, OMA, eggNOG, InterProScan, Swiss-Prot names, `table2asn`) are downloaded by rules into `snakemake/resources/`, at the versions pinned in `snakemake/config.yaml`.

## Figures
The scripts in `figures/src/` draw the four manuscript figures from the small input files in `figures/src/data/`; nothing from the cluster is needed. Output (PDF and 300 dpi PNG) goes to `figures/` and is not tracked.

```
cd figures/src
python3 fig1_workflow.py      # likewise fig2_reads_depth.py, fig3_triclad_comparison.py, fig4_mitogenome.py
```

| Figure | Script | Reads (in `figures/src/data/`) |
|---|---|---|
| 1, workflow | `fig1_workflow.py` | no files; the numbers are typed into the script |
| 2, reads and depth | `fig2_reads_depth.py` | `readlen_{initial,filtered}_Non_weighted.tsv` (binned read lengths), `NanoStats_{raw,filtered}.txt`, `PB.stat` and `cutoffs` (purge_dups depth histogram and cutoffs) |
| 3, triclad comparison | `fig3_triclad_comparison.py` | `planarian_genomes.tsv`, `busco/short_summary.*.txt` |
| 4, mitogenome | `fig4_mitogenome.py` | `mito_features.tsv` (gene coordinates), `mito_gc_windows.tsv` (GC count per 200 bp window) |

All four can be redrawn from this repository. Two inputs were derived from files that are not here, and the scripts that made them are included:
- Figure 2 read lengths: `extract_nanoplot_hist.py`, from the NanoPlot HTML reports in `snakemake/results/qc/`.
- Figure 4 tables: `extract_mito_tables.py`, from the annotated mitogenome (GenBank QB207629). That record is private until publication, so the sequence is not in this repository.

`figstyle.py` holds the shared style. The published figures were drawn on macOS with Python 3.12.7, matplotlib 3.10.8, numpy 2.2.4, pandas 2.2.3 and the Arial font; other versions or a system without Arial will shift text slightly. The figure scripts were added after the v1.0.0 release and are not in that archive.

## Environments
- `planaria-env` (`environment.yml`): `mamba env create`. Most rules use it.
- `braker-env` (`snakemake/envs/braker.yaml`): BRAKER3. GeneMark-ETP is not on bioconda; the file explains how it is cloned into the env.
- `omark-env` (`snakemake/envs/omark.yaml`): OMArk 0.5.0, which does not solve into `planaria-env`.
- `mitos-env` (`snakemake/envs/mitos.yaml`) and `mito-annot-env` (`snakemake/envs/mito_annot.yaml`): MITOS2, and ARAGORN / tRNAscan-SE / table2asn for the mitogenome.

`environment.yml` is a full export of `planaria-env` with exact builds. For the other four, the files above are the specs to create them from, and `snakemake/envs/exported/` has full exports of the environments as installed on BOSE (linux-64).

### Install racon
`mamba install gtest`
`git clone https://github.com/lbcb-sci/racon && cd racon && git checkout 1.5.0 && mkdir build && cd build`
`cmake -DCMAKE_BUILD_TYPE=Release .. && make`

The workflow runs it from `./racon/build/bin/racon`.

## Sample provenance
- *G. dorotocephala* asexual clonal line MA-C2 (2n = 24; Almazan et al. 2018) from Labib Rouhana (UMass Boston), mucus-stripped (NAC) and flash-frozen 2025-06-25 in 1/10/20/30/50 mg aliquots (~5 mg per animal).
- HMW DNA was extracted by the UWBC from **two 50 mg tubes (20 animals)** using Grohme et al. 2018 S1.3–S1.4 (GuSCN/sarkosyl lysis + CTAB cleanup). The first attempt, with the Nanobind kit on the 10–50 mg tubes, failed and was not sequenced.
- **One** SQK-LSK114-XL library was run on **two** PromethION R10.4.1 flow cells (`Planaria1` = 4650P, `Planaria2` = 4651P), which are technical replicates of the same DNA. Basecalling used SUP v4.3.0 (Dorado in MinKNOW 24.11).
- The UWBC may still hold unused aliquots (3× 10 mg, 3× 20 mg, 3× 30 mg, 1× 50 mg, 4× 1 mg).
- RNA-seq for annotation: four MA-C2 runs from BioProject PRJNA317859 (Almazan et al. 2018).

## NCBI
BioProject **PRJNA1545025**, BioSample **SAMN64250158**, locus_tag prefix **ADAYWY**. Genome assembly: WGS **JCFHDI000000000** (this version JCFHDI010000000), with annotation. Mitochondrial genome: GenBank **QB207629**. Raw reads: SRA **SRR41252593** (3 files). All records are private until 2027-10-16 or publication. Submission steps: [ncbi_submission/README.md](ncbi_submission/README.md).

Full methods: [METHODS.md](METHODS.md).

## One-off checks (outside the workflow)
- `polish_test/`: Dorado polish (model matched to sup@v4.3.0) vs Medaka on the 1,337 contigs carrying BUSCO hits; both gave C 68.3% (metazoa_odb10, genome mode).
- `smed_baseline/`: BUSCO on the two *S. mediterranea* assemblies, run the same way as ours.
- `exploratory/`: 2025 notebook, read-handling scripts and QC from before the workflow, and an inconclusive allele-frequency ploidy check (`exploratory/ploidy_check/`); none used for results.

## Citation
Archived on Zenodo. Version used in the paper: v1.0.0, https://doi.org/10.5281/zenodo.25248945 (all versions: https://doi.org/10.5281/zenodo.25248944). See also [CITATION.cff](CITATION.cff).

## License
Code is released under the MIT License ([LICENSE](LICENSE)).
