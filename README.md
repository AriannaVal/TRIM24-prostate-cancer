# TRIM24 in Castration-Resistant Prostate Cancer

Code and analysis pipelines accompanying the manuscript
**"TRIM24 degradation counteracts adaptation to androgen receptor inhibition
in prostate cancer"** (under review).

## Overview

This repository contains the computational analyses for a study on TRIM24 as a
driver of castration resistance and lineage plasticity in prostate cancer:

- Bulk RNA-seq: STAR alignment, DESeq2 differential expression, GSEA
- ChIP-seq (H3K27ac, TRIM24, AR, STAT3, AR-V7): peak calling, motif
  enrichment, differential binding
- Single-cell RNA-seq of PDX models (LuCaP-147 HS/CR): human/mouse species
  discrimination, integration, cell-state and pathway scoring
- Whole-exome sequencing of matched PDX pairs: PDX-aware alignment and
  somatic variant calling
- Clinical cohort analyses: TRIM24 activity signature (ssGSEA), survival
  modelling, and correlation with mutations and copy-number alterations

Methods are described in
[`docs/Computational_Methods.md`](docs/Computational_Methods.md). Wet-lab
protocols are in the Supplementary Information of the paper.

## Repository structure

```
TRIM24-prostate-cancer/
├── docs/
│   └── Computational_Methods.md      # computational methods from the paper
├── scripts/
│   ├── rnaseq/                       # STAR alignment, DESeq2, GSEA
│   ├── chipseq/                      # nf-core/chipseq, MACS3, HOMER, edgeR
│   ├── scrnaseq/                     # Seurat integration, SingleR, MAGIC, MAST
│   ├── wes/                          # PDX alignment, GATK Mutect2, ANNOVAR
│   ├── survival_and_signatures/      # ssGSEA, Kaplan-Meier, Cox, NTP radar plots
│   └── genomic_correlations/         # mutation/CNA vs. signature correlations
├── requirements.txt                  # Python dependencies
├── environment_r.yml                 # R/Bioconductor dependencies
└── LICENSE
```

## Data availability

Sequencing data have been deposited in NCBI GEO under the following
accessions (currently private; scheduled public release **1 April 2027**):

| Accession | Dataset | Samples |
|-----------|---------|---------|
| [GSE267347](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE267347) | TRIM24 degradation counteracts adaptation to androgen receptor inhibition in prostate cancer (overall series) | 125 |
| [GSE267345](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE267345) | RNA-seq | 21 |
| [GSE267346](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE267346) | scRNA-seq | 17 |
| [GSE287632](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE287632) | ChIP-seq | — |

Whole-exome sequencing of the LuCaP147-HS and LuCaP147-CR PDX models is
deposited in NCBI SRA under BioProject
[PRJNA1213694](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1213694)
(study SRP558669):

| Run | BioSample | Sample |
|-----|-----------|--------|
| SRR32060185 | SAMN46343533 | LuCaP147_rep1 |
| SRR32060184 | SAMN46343534 | LuCaP147_rep2 |
| SRR32060183 | SAMN46343535 | LuCaP147CR_rep1 |
| SRR32060182 | SAMN46343536 | LuCaP147CR_rep2 |

- Clinical cohorts (SU2C, IOSI, Basel TMA): governed by data use agreements;
  contact the corresponding author for access requests.

## Code availability / how to use this repo

1. Create a conda/R environment from `requirements.txt` / `environment_r.yml`.
2. Each `scripts/<analysis>/` folder contains numbered scripts intended to be
   run in order; see comments at the top of each file for expected inputs
   and outputs, mirroring the corresponding section of
   `docs/Computational_Methods.md`.
3. Replace the placeholder paths (`data/`, sample sheets, reference genome
   paths) with your local paths before running.

## Citation

If you use this code, please cite:

> Bossi D, Vallerga A, Salfi G, Formaggio N, Ceserani V, Zhang J,
> Bernasocchi T, Rinaldi A, Bubendorf L, Mosole S, Corey E, Bolis M,
> Pecoraro M, Geiger R, Karthaus WR, Barizzi J, Pereira Mestre R, Wang J,
> Theurillat J-P. TRIM24 degradation counteracts adaptation to androgen
> receptor inhibition in prostate cancer. [Journal] ([year]).

Preprint: [bioRxiv 2025.08.21.671529](https://doi.org/10.1101/2025.08.21.671529)

## Contact

Corresponding authors:

- **Jean-Philippe Theurillat** — Institute of Oncology Research (IOR),
  Bellinzona, Switzerland — jean-philippe.theurillat@ior.usi.ch
- **Jichang Zhang** — Institute of Oncology Research (IOR), Bellinzona,
  Switzerland — jichang.zhang@ior.usi.ch
- **Arianna Vallerga** — Istituto di Ricerche Farmacologiche Mario Negri
  IRCCS, Milan, Italy — arianna.vallerga@marionegri.it
