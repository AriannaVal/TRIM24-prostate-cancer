#!/usr/bin/env bash
# ChIP-seq primary processing via nf-core/chipseq (v2.1.0)
# Mirrors: "ChIP-Sequencing Data Processing and Peak Calling"
# Marks: H3K27ac, TRIM24, AR, STAT3, AR-V7 + matched inputs
# Input controls reused from GSE252897 (see Methods)
set -euo pipefail

nextflow run nf-core/chipseq -r 2.1.0 \
  -profile singularity \
  --input samplesheet.csv \
  --genome GRCh38 \
  --aligner bowtie2 \
  --macs_gsize 2913022398 \
  --narrow_peak \
  --outdir results/chipseq/nfcore_chipseq
