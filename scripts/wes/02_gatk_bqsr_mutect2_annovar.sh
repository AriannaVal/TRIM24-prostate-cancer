#!/usr/bin/env bash
# GATK Best Practices (v4.4.0): read groups, BQSR, Mutect2, ANNOVAR annotation
# Mirrors: "Exome-Sequencing Data Processing and Mutation Calling"
set -euo pipefail

SAMPLE=$1
TUMOR_BAM="results/wes/$SAMPLE/${SAMPLE}.grch38.sorted.bam"
REF="ref/GRCh38.fa"
DBSNP="ref/dbsnp.vcf.gz"
MILLS="ref/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz"
PON="ref/panel_of_normals.vcf.gz"
GNOMAD="ref/af-only-gnomad.hg38.vcf.gz"
OUT_DIR="results/wes/$SAMPLE"

# 1. Merge unmapped + mapped reads to retain full read info, mark duplicates
gatk MarkDuplicates -I "$TUMOR_BAM" -O "$OUT_DIR/dedup.bam" -M "$OUT_DIR/dup_metrics.txt"

# 2. Base Quality Score Recalibration
gatk BaseRecalibrator \
  -I "$OUT_DIR/dedup.bam" -R "$REF" \
  --known-sites "$DBSNP" --known-sites "$MILLS" \
  -O "$OUT_DIR/recal_data.table"

gatk ApplyBQSR \
  -I "$OUT_DIR/dedup.bam" -R "$REF" \
  --bqsr-recal-file "$OUT_DIR/recal_data.table" \
  -O "$OUT_DIR/recalibrated.bam"

# 3. Variant calling restricted to exonic targets, with PoN + gnomAD germline resource
gatk Mutect2 \
  -R "$REF" \
  -I "$OUT_DIR/recalibrated.bam" \
  -L ref/exome_targets.interval_list \
  --panel-of-normals "$PON" \
  --germline-resource "$GNOMAD" \
  -O "$OUT_DIR/${SAMPLE}.mutect2.vcf.gz"

gatk IndexFeatureFile -I "$OUT_DIR/${SAMPLE}.mutect2.vcf.gz"

# 4. ANNOVAR annotation (RefGene, cytoBand, avsnp147, ClinVar, COSMIC)
convert2annovar.pl -format vcf4 "$OUT_DIR/${SAMPLE}.mutect2.vcf.gz" > "$OUT_DIR/${SAMPLE}.avinput"
table_annovar.pl "$OUT_DIR/${SAMPLE}.avinput" humandb/ \
  -buildver hg38 \
  -out "$OUT_DIR/${SAMPLE}.annovar" \
  -remove \
  -protocol refGene,cytoBand,avsnp147,clinvar_20221231,cosmic96_coding \
  -operation g,r,f,f,f \
  -nastring .
