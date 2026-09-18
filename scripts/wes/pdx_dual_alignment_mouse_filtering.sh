#!/usr/bin/env bash
# PDX WES: hybrid human/mouse alignment + mouse-read removal + re-alignment to GRCh38
# Mirrors: "Exome-Sequencing Data Processing and Mutation Calling"
# LuCaP147-HS / LuCaP147-CR, paired-end 108bp, BWA-MEM
set -euo pipefail

R1=$1   # e.g. data/wes/LuCaP147_HS_R1.fastq.gz
R2=$2
SAMPLE=$3
HYBRID_REF="ref/GRCh38_GRCm39_hybrid.fa"
HUMAN_REF="ref/GRCh38.fa"
OUT_DIR="results/wes/$SAMPLE"
THREADS=8

mkdir -p "$OUT_DIR"

# 1. Align to hybrid human+mouse genome
bwa mem -t "$THREADS" "$HYBRID_REF" "$R1" "$R2" \
  | samtools sort -@ "$THREADS" -o "$OUT_DIR/hybrid.sorted.bam" -
samtools index "$OUT_DIR/hybrid.sorted.bam"

# 2. Remove reads aligning to mouse (GRCm39) chromosomes
MOUSE_CHRS=$(grep '^>' ref/GRCm39.fa | sed 's/>//' | tr '\n' ' ')
samtools view -b "$OUT_DIR/hybrid.sorted.bam" \
  $(samtools view -H "$OUT_DIR/hybrid.sorted.bam" | grep '^@SQ' | cut -f2 | sed 's/SN://' \
    | grep -v -F -w -f <(echo "$MOUSE_CHRS" | tr ' ' '\n')) \
  > "$OUT_DIR/human_only.bam"

# 3. Convert filtered BAM back to FASTQ
samtools sort -n -@ "$THREADS" -o "$OUT_DIR/human_only.nsorted.bam" "$OUT_DIR/human_only.bam"
samtools fastq -1 "$OUT_DIR/human_only_R1.fastq.gz" -2 "$OUT_DIR/human_only_R2.fastq.gz" \
  "$OUT_DIR/human_only.nsorted.bam"

# 4. Re-align filtered reads against GRCh38 only
bwa mem -t "$THREADS" -R "@RG\tID:$SAMPLE\tSM:$SAMPLE\tPL:ILLUMINA\tLB:$SAMPLE" \
  "$HUMAN_REF" "$OUT_DIR/human_only_R1.fastq.gz" "$OUT_DIR/human_only_R2.fastq.gz" \
  | samtools sort -@ "$THREADS" -o "$OUT_DIR/${SAMPLE}.grch38.sorted.bam" -
samtools index "$OUT_DIR/${SAMPLE}.grch38.sorted.bam"

echo "Human-filtered, GRCh38-aligned BAM: $OUT_DIR/${SAMPLE}.grch38.sorted.bam"
