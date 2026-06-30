#!/bin/bash
set -euo pipefail

###############################
# RNA-seq pipeline for identifying suitable markers of viability and vitality in two agronomically important Amaranthus species
# Script written by: Kathleen Nolan for the Canadian Food Inspection Agency (CFIA), January-June 2026
###############################


# Software versions:
# fastqc v0.11.9
# multiqc v1.1.13
# fastp v0.23
# hisat2 v2.2.1
# samtools v1.1.18
# subread (featureCounts) v2.0.6
# orthofinder v2.5
# diamond v2.0


# Resolve directories
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(dirname "$SCRIPT_DIR")"

###############################
# PATHS
###############################

# Data
RAW="$ROOT_DIR/02_data/raw"
TRIM="$ROOT_DIR/02_data/trimmed"
COUNTS="$ROOT_DIR/02_data/processed"

# Split species directories (created during run)
TRIM_PALM="$TRIM/palmeri"
TRIM_TUB="$TRIM/tuberculatus"

BAM_PALM="$TRIM_PALM/bam"
BAM_TUB="$TRIM_TUB/bam"

# Reference
REF_DIR="$ROOT_DIR/02_data/reference"

FASTA_PALM="$REF_DIR/Amaranthus_palmeri.fa"
FASTA_TUB="$REF_DIR/Amaranthus_tuberculatus.fa"

GTF_PALM="$REF_DIR/palmeri_fc_lcl.gtf"
GTF_TUB="$REF_DIR/tuberc_fc_lcl.gtf"

PROT_PALM="$REF_DIR/palmeri.proteins.faa"
PROT_TUB="$REF_DIR/tuberculatus.proteins.faa"

# NOTE: assumes HISAT2 indices already exist
REF_PALM="$REF_DIR/palmeri_hisat2_index/palmeri"
REF_TUB="$REF_DIR/tuberc_hisat2_index/tuberc"

# Orthofinder
ORTHO_DIR="$ROOT_DIR/03_orthology"

# QC output
QC_DIR="$ROOT_DIR/04_results/qa_qc"

###############################
# 1. QUALITY CONTROL
###############################

mkdir -p "$QC_DIR/fastqc" "$QC_DIR/multiqc"

fastqc "$RAW"/*.fastq.gz -o "$QC_DIR/fastqc"
multiqc "$QC_DIR/fastqc" -o "$QC_DIR/multiqc"

###############################
# 2. TRIMMING
###############################

mkdir -p "$TRIM_PALM" "$TRIM_TUB"

cd "$RAW"

for r1 in *_R1_001.fastq.gz; do
    r2="${r1/_R1_001/_R2_001}"
    base="${r1%%_R1_001.fastq.gz}"

    # Route based on sample naming
    if [[ "$base" == *palm* || "$base" == *PALM* ]]; then
        OUT="$TRIM_PALM"
    else
        OUT="$TRIM_TUB"
    fi

    fastp \
        --in1 "$r1" \
        --in2 "$r2" \
        --out1 "$OUT/${base}_R1.trimmed.fastq.gz" \
        --out2 "$OUT/${base}_R2.trimmed.fastq.gz" \
        --detect_adapter_for_pe \
        --thread 4
done

###############################
# 3. ALIGNMENT (HISAT2)
###############################

module load hisat2 samtools

mkdir -p "$BAM_PALM" "$BAM_TUB"

# Palmeri
for R1 in "$TRIM_PALM"/*_R1.trimmed.fastq.gz; do
    R2="${R1/_R1/_R2}"
    sample=$(basename "$R1" _R1.trimmed.fastq.gz)

    hisat2 -p 16 \
        --rna-strandness RF \
        --dta \
        -x "$REF_PALM" \
        -1 "$R1" -2 "$R2" \
    | samtools sort -@ 8 -o "$BAM_PALM/${sample}.bam"

    samtools index "$BAM_PALM/${sample}.bam"
done

# Tuberculatus
for R1 in "$TRIM_TUB"/*_R1.trimmed.fastq.gz; do
    R2="${R1/_R1/_R2}"
    sample=$(basename "$R1" _R1.trimmed.fastq.gz)

    hisat2 -p 16 \
        --rna-strandness RF \
        --dta \
        -x "$REF_TUB" \
        -1 "$R1" -2 "$R2" \
    | samtools sort -@ 8 -o "$BAM_TUB/${sample}.bam"

    samtools index "$BAM_TUB/${sample}.bam"
done

###############################
# 4. FEATURECOUNTS
###############################

mkdir -p "$COUNTS"

featureCounts \
  -T 8 -s 2 -p -B \
  -t exon -g gene_id \
  -a "$GTF_PALM" \
  -o "$COUNTS/palmeri_counts_ref.txt" \
  "$BAM_PALM"/*.bam

featureCounts \
  -T 8 -s 2 -p -B \
  -t exon -g gene_id \
  -a "$GTF_TUB" \
  -o "$COUNTS/tuberc_counts.txt" \
  "$BAM_TUB"/*.bam

###############################
# 5. ORTHOFINDER
###############################

module load orthofinder

mkdir -p "$ORTHO_DIR/input"

cp "$PROT_PALM" "$ORTHO_DIR/input/"
cp "$PROT_TUB" "$ORTHO_DIR/input/"

# Clean FASTA
for file in "$ORTHO_DIR/input/"*.faa; do
    sed -i '/^>/! s/\./X/g' "$file"
    sed -i '/^>/! s/[0-9]//g; /^>/! s/ //g' "$file"
done

orthofinder \
    -f "$ORTHO_DIR/input" \
    -t 16 \
    -a 16 \
    -S diamond

echo "Pipeline completed successfully at $(date)"

