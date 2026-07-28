#!/usr/bin/env bash
# Motif enrichment in ChIP-seq peaks
# Mirrors: "Motif analysis in ChIP-seq peaks" (HOMER findMotifsGenome.pl, 500bp window, GRCh38)
set -euo pipefail

PEAK_DIR="results/chipseq/nfcore_chipseq/bwa/merged_library/macs2/narrowPeak"
GENOME="GRCh38"
OUT_DIR="results/chipseq/homer_motifs"
mkdir -p "$OUT_DIR"

for peak in "$PEAK_DIR"/*.narrowPeak; do
  sample=$(basename "$peak" .narrowPeak)
  findMotifsGenome.pl "$peak" "$GENOME" "$OUT_DIR/$sample" \
    -size 500 \
    -p 8
done
