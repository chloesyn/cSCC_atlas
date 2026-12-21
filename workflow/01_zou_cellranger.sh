#!/usr/bin/env bash
# Zou et al. scRNA-seq: rename SRA fastqs to cellranger naming, then run cellranger count.
# Set paths via environment variables (no hard-coded home dirs).
set -euo pipefail
FASTQ_DIR=${FASTQ_DIR:?dir with *_1.fastq.gz / *_2.fastq.gz}
REF=${REF:?path to refdata-gex-GRCh38-2020-A}
cd "$FASTQ_DIR"
for fq in *_1.fastq.gz; do mv "$fq" "${fq/_1.fastq.gz/_S1_L001_R1_001.fastq.gz}"; done
for fq in *_2.fastq.gz; do mv "$fq" "${fq/_2.fastq.gz/_S1_L001_R2_001.fastq.gz}"; done
for fq in *_S1_L001_R2_001.fastq.gz; do
  s=$(basename "$fq" | cut -d _ -f 1)
  cellranger count --id="run_count_zouetal_$s" --fastqs="$FASTQ_DIR" \
    --transcriptome="$REF" --sample="$s" --localcores=20 --localmem=50
done
