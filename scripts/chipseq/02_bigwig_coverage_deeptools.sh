#!/usr/bin/env bash
# Genome-wide coverage tracks + replicate merging + peak intensity comparison
# Mirrors: "ChIP-Sequencing Data Processing and Peak Calling" (deepTools 3.5.5)
set -euo pipefail

BAM_DIR="results/chipseq/nfcore_chipseq/bwa/merged_library"
OUT_DIR="results/chipseq/bigwig"
EFFECTIVE_GENOME_SIZE=2913022398
mkdir -p "$OUT_DIR"

# 1. Per-replicate RPGC-normalized bigWig
for bam in "$BAM_DIR"/*.markdup.sorted.bam; do
  sample=$(basename "$bam" .markdup.sorted.bam)
  bamCoverage \
    --bam "$bam" \
    --outFileName "$OUT_DIR/${sample}.rpgc.bw" \
    --normalizeUsing RPGC \
    --effectiveGenomeSize "$EFFECTIVE_GENOME_SIZE" \
    --binSize 10
done

# 2. Merge biological replicates per condition (mean signal)
# Example: TRIM24 condition A, replicates 1 and 2
bigwigCompare \
  -b1 "$OUT_DIR/TRIM24_condA_rep1.rpgc.bw" \
  -b2 "$OUT_DIR/TRIM24_condA_rep2.rpgc.bw" \
  --operation mean \
  -o "$OUT_DIR/TRIM24_condA_merged.bw"

# 3. Signal profile / heatmap over merged peak set (+/- 3kb around peak summit)
computeMatrix reference-point \
  -S "$OUT_DIR"/*_merged.bw \
  -R results/chipseq/peaks/consensus_peaks.bed \
  --referencePoint center \
  -b 3000 -a 3000 \
  -o "$OUT_DIR/matrix.gz"

plotProfile -m "$OUT_DIR/matrix.gz" -o "$OUT_DIR/profile.pdf"
plotHeatmap  -m "$OUT_DIR/matrix.gz" -o "$OUT_DIR/heatmap.pdf"
