#!/usr/bin/env bash
set -euo pipefail
set -x

BASE_DIR="/home/mhervas/TFM/Candida_auris"
SAMPLES_FILE="${BASE_DIR}/samples_2x2_1.txt"
LOG_DIR="${BASE_DIR}/logs"

DATA_DIR="/data/tfm/C_auris"
ALIGN_DIR="${DATA_DIR}/alignments/2x2_alignments/00220x00443"

REF="/home/mhervas/TFM/databases/C_auris/C_auris_B8441_V3.fa"
GFF="/home/mhervas/TFM/databases/C_auris/genomic.gff"

mkdir -p "$LOG_DIR"

########################################
# PIPELINE DE VARIANTES
########################################

while IFS= read -r RUN; do

    RUN=$(echo "$RUN" | tr -d '\r')
    [[ -z "$RUN" ]] && continue
    [[ "$RUN" =~ ^# ]] && continue

    echo "Procesando variantes de $RUN"

    RUN_ALIGN_DIR="${ALIGN_DIR}/${RUN}"

    SORTED_BAM="${RUN_ALIGN_DIR}/${RUN}.sorted.bam"

    RAW_VCF="${RUN_ALIGN_DIR}/${RUN}.raw.vcf.gz"
    FILT_VCF="${RUN_ALIGN_DIR}/${RUN}.filtered.vcf.gz"
    CSQ_VCF="${RUN_ALIGN_DIR}/${RUN}.csq.vcf.gz"

    VCF_TSV="${RUN_ALIGN_DIR}/${RUN}.variants.csq.tsv"

    ########################################
    # VARIANT CALLING
    ########################################

    bcftools mpileup \
        -Ou \
        -f "$REF" \
        "$SORTED_BAM" \
        2> "${LOG_DIR}/${RUN}.bcftools_mpileup.log" | \
    bcftools call \
        -mv \
        -Oz \
        -o "$RAW_VCF" \
        --ploidy 1 \
        2> "${LOG_DIR}/${RUN}.bcftools_call.log"

    bcftools index "$RAW_VCF" \
        2> "${LOG_DIR}/${RUN}.bcftools_index_raw.log"

    ########################################
    # FILTRADO MÍNIMO DE FIABILIDAD
    ########################################

    bcftools filter \
        -i 'QUAL>=30 && DP>=10' \
        -Oz \
        -o "$FILT_VCF" \
        "$RAW_VCF" \
        2> "${LOG_DIR}/${RUN}.bcftools_filter.log"

    bcftools index "$FILT_VCF" \
        2> "${LOG_DIR}/${RUN}.bcftools_index_filt.log"

    ########################################
    # ANOTACIÓN PROTEICA CON bcftools csq
    ########################################

    bcftools csq \
    --local-csq \
    -f "$REF" \
    -g "$GFF" \
    "$FILT_VCF" \
    -Oz \
    -o "$CSQ_VCF" \
    2> "${LOG_DIR}/${RUN}.bcftools_csq.log"

    bcftools index "$CSQ_VCF" \
        2> "${LOG_DIR}/${RUN}.bcftools_index_csq.log"

    ########################################
    # TABLA AUXILIAR PARA R
    ########################################

    echo -e "CHROM\tPOS\tREF\tALT\tQUAL\tDP\tAD\tGT\tBCSQ" > "$VCF_TSV"

    bcftools query \
        -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%DP\t[%AD]\t[%GT]\t%BCSQ\n' \
        "$CSQ_VCF" \
        >> "$VCF_TSV"

    echo "$RUN variantes completadas"

done < "$SAMPLES_FILE"