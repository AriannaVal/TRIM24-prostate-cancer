#!/usr/bin/env bash
# STAR two-pass alignment + gene-level quantification
# Mirrors: "Gene Expression Quantification of Bulk RNA-Seq Data"
# Reference: GRCh38.p13, Gencode v37 GTF
set -euo pipefail

GENOME_DIR="ref/STAR_index_GRCh38p13"
GTF="ref/gencode.v37.annotation.gtf"
FASTQ_DIR="data/rnaseq/fastq"
OUT_DIR="results/rnaseq/star"
THREADS=8

mkdir -p "$OUT_DIR"

for R1 in "$FASTQ_DIR"/*_R1.fastq.gz; do
  sample=$(basename "$R1" _R1.fastq.gz)
  R2="$FASTQ_DIR/${sample}_R2.fastq.gz"
  sample_out="$OUT_DIR/$sample/"
  mkdir -p "$sample_out"

  # FastQC first (v0.11.9 in the manuscript)
  fastqc -o "$sample_out" "$R1" ${R2:+"$R2"}

  STAR \
    --runThreadN "$THREADS" \
    --genomeDir "$GENOME_DIR" \
    --sjdbGTFfile "$GTF" \
    --twopassMode Basic \
    --readFilesIn "$R1" ${R2:+"$R2"} \
    --readFilesCommand zcat \
    --quantMode GeneCounts \
    --outSAMtype BAM SortedByCoordinate \
    --outFileNamePrefix "$sample_out"
done

echo "Done. Per-sample ReadsPerGene.out.tab files are in $OUT_DIR/<sample>/"
