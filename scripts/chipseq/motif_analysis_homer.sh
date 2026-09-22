#!/usr/bin/env bash
# Motif enrichment in ChIP-seq peaks
# HOMER findMotifsGenome.pl, 500 bp window centred on each region, GRCh38
# Input: BED files of the regions of interest, obtained by merging the MACS3
# narrowPeak intervals of the biological replicates of each condition with
# GenomicRanges::reduce
set -euo pipefail

BED_DIR="data/chipseq/consensus_peaks"
GENOME="hg38"
OUT_DIR="results/chipseq/homer_motifs"
mkdir -p "$OUT_DIR"

for bed in "$BED_DIR"/*.bed; do
  sample=$(basename "$bed" .bed)
  findMotifsGenome.pl "$bed" "$GENOME" "$OUT_DIR/$sample" \
    -size 500 \
    -p 20
done
