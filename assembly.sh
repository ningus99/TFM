#!/usr/bin/env bash
set -euo pipefail
set -x

BASE_DIR="/home/mhervas/TFM/Candida_albicans"
SAMPLES_FILE="${BASE_DIR}/samples.txt"
LOG_DIR="${BASE_DIR}/logs"

DATA_DIR="/data/tfm/C_albicans"
RAW_DIR="${DATA_DIR}/raw_reads"
QC_DIR="${DATA_DIR}/QC_reads"

GENOME_SIZE=14300000

mkdir -p "$RAW_DIR" "$QC_DIR" "$LOG_DIR"

########################################
# FUNCIONES
########################################

sample_stats() {
  zcat "$1" | awk -v sample="$2" -v nreads=25000 '
    NR%4==2 {
      real_n++
      if (n < nreads) {
        n++
        L=length($0)
        t+=L
        sq+=L*L
      }
    }
    END {
      if (n > 0) {
        m=t/n
        v=sq/n-m*m
        printf("%s\t%d\t%f\t%f\n", sample, real_n, m, v)
      } else {
        printf("%s\t0\t0.0\t0.0\n", sample)
      }
    }'
}

########################################
# PIPELINE
########################################

while IFS= read -r RUN; do

    RUN=$(echo "$RUN" | tr -d '\r')
    [[ -z "$RUN" ]] && continue
    [[ "$RUN" =~ ^# ]] && continue

    echo "Procesando $RUN"

    RUN_RAW_DIR="${RAW_DIR}/${RUN}"
    RUN_QC_DIR="${QC_DIR}/${RUN}"

    mkdir -p "$RUN_RAW_DIR" "$RUN_QC_DIR"

    SUMMARY="${RUN_QC_DIR}/${RUN}_summary.stats"
    FASTP_JSON="${RUN_QC_DIR}/${RUN}.fastp.json"
    FASTP_HTML="${RUN_QC_DIR}/${RUN}.fastp.html"

    echo -e "#sample_name\tn_of_reads\tmean_read_len\tvar_read_len" > "$SUMMARY"

    ########################################
    # DESCARGA
    ########################################

    prefetch "$RUN" \
        --output-directory "$RUN_RAW_DIR" \
        > "${LOG_DIR}/${RUN}.prefetch.log" 2>&1

    fasterq-dump "${RUN_RAW_DIR}/${RUN}/${RUN}.sra" \
        --split-files \
        --threads 6 \
        --outdir "$RUN_RAW_DIR" \
        --temp "$RUN_RAW_DIR/tmp" \
        > "${LOG_DIR}/${RUN}.fasterq.log" 2>&1

    ########################################
    # COMPRESIÓN
    ########################################

    gzip "${RUN_RAW_DIR}/${RUN}_1.fastq"
    gzip "${RUN_RAW_DIR}/${RUN}_2.fastq"

    R1="${RUN_RAW_DIR}/${RUN}_1.fastq.gz"
    R2="${RUN_RAW_DIR}/${RUN}_2.fastq.gz"

    ########################################
    # SUMMARY RAW
    ########################################

    sample_stats "$R1" "${RUN}_R1_raw" >> "$SUMMARY"
    sample_stats "$R2" "${RUN}_R2_raw" >> "$SUMMARY"

    ########################################
    # MINLEN dinámico
    ########################################

    MINLEN=$(zcat "$R1" | awk -v nreads=25000 '
NR%4==2 && n<nreads {
  n++
  t+=length($0)
}
END {
  if (n>0) printf "%.0f", (t/n)/2
  else print 0
}')
    echo "MINLEN para $RUN: $MINLEN"

    ########################################
    # FASTP
    ########################################

    fastp \
        -i "$R1" \
        -I "$R2" \
        -o "${RUN_QC_DIR}/${RUN}_QC.R1.fastq.gz" \
        -O "${RUN_QC_DIR}/${RUN}_QC.R2.fastq.gz" \
        --thread 8 \
        --detect_adapter_for_pe \
        --cut_front \
        --cut_right \
        --cut_mean_quality 25 \
        --length_required "$MINLEN" \
        --trim_poly_g \
        --n_base_limit 5 \
        --low_complexity_filter \
        --html "$FASTP_HTML" \
        --json "$FASTP_JSON" \
        > "${LOG_DIR}/${RUN}.fastp.log" 2>&1

    QC_R1="${RUN_QC_DIR}/${RUN}_QC.R1.fastq.gz"
    QC_R2="${RUN_QC_DIR}/${RUN}_QC.R2.fastq.gz"

    ########################################
    # SUMMARY QC
    ########################################

    sample_stats "$QC_R1" "${RUN}_R1_QC" >> "$SUMMARY"
    sample_stats "$QC_R2" "${RUN}_R2_QC" >> "$SUMMARY"

    ########################################
    # HOST REMOVAL: phiX174 + hg38
    ########################################

    CURRENT_R1="$QC_R1"
    CURRENT_R2="$QC_R2"

    for hostDNA in phiX174 hg38; do

        IN1="${RUN_QC_DIR}/${RUN}_in_${hostDNA}.R1.fastq.gz"
        IN2="${RUN_QC_DIR}/${RUN}_in_${hostDNA}.R2.fastq.gz"
        OUTPAT="${RUN_QC_DIR}/${RUN}_no_${hostDNA}.R%.fastq.gz"
        BWT_ERR="${RUN_QC_DIR}/${RUN}.bowtie2_${hostDNA}.stderr.txt"

        mv "$CURRENT_R1" "$IN1"
        mv "$CURRENT_R2" "$IN2"

        rm -f "${RUN_QC_DIR}/${RUN}_no_${hostDNA}.R1.fastq.gz" \
              "${RUN_QC_DIR}/${RUN}_no_${hostDNA}.R2.fastq.gz" \
              "$BWT_ERR" 2>/dev/null || true

        bowtie2 \
          -x "/home/mhervas/TFM/databases/${hostDNA}/${hostDNA}" \
          -1 "$IN1" \
          -2 "$IN2" \
          -S /dev/null \
          -p 6 \
          --un-conc-gz "$OUTPAT" \
          2> "$BWT_ERR"

        rm -f "$IN1" "$IN2"

        CURRENT_R1="${RUN_QC_DIR}/${RUN}_no_${hostDNA}.R1.fastq.gz"
        CURRENT_R2="${RUN_QC_DIR}/${RUN}_no_${hostDNA}.R2.fastq.gz"

        if [ ! -s "$CURRENT_R1" ] || [ ! -s "$CURRENT_R2" ]; then
            echo "[ERROR] ${RUN}: fallo en host removal (${hostDNA})"
            continue 2
        fi

        sample_stats "$CURRENT_R1" "${RUN}_R1_QC_no${hostDNA}" >> "$SUMMARY"
        sample_stats "$CURRENT_R2" "${RUN}_R2_QC_no${hostDNA}" >> "$SUMMARY"

        echo "[INFO] ${RUN}: host removal ${hostDNA} completado"
    done

    mv "$CURRENT_R1" "$QC_R1"
    mv "$CURRENT_R2" "$QC_R2"

    echo "[INFO] ${RUN}: host removal completo"

    ########################################
    # RETENCIÓN FINAL
    ########################################

    RAW_R1_READS=$(awk -v s="${RUN}_R1_raw" '$1==s {print $2}' "$SUMMARY")
    FINAL_R1_READS=$(awk -v s="${RUN}_R1_QC_nohg38" '$1==s {print $2}' "$SUMMARY")

    FINAL_PCT_KEPT=$(awk -v a="$FINAL_R1_READS" -v b="$RAW_R1_READS" '
    BEGIN {
      if (b>0) printf "%.2f", (a/b)*100;
      else print "0.00";
    }')

    echo -e "${RUN}_final_retention_pct\t${FINAL_R1_READS}/${RAW_R1_READS}\t${FINAL_PCT_KEPT}\tNA" >> "$SUMMARY"
    echo "[INFO] $RUN retención final = ${FINAL_PCT_KEPT}%"

    ########################################
    # PROFUNDIDAD TEÓRICA FINAL
    ########################################

    N1=$(awk -v s="${RUN}_R1_QC_nohg38" '$1==s {print $2}' "$SUMMARY")
    L1=$(awk -v s="${RUN}_R1_QC_nohg38" '$1==s {print $3}' "$SUMMARY")
    N2=$(awk -v s="${RUN}_R2_QC_nohg38" '$1==s {print $2}' "$SUMMARY")
    L2=$(awk -v s="${RUN}_R2_QC_nohg38" '$1==s {print $3}' "$SUMMARY")

    DEPTH=$(awk -v n1="$N1" -v l1="$L1" -v n2="$N2" -v l2="$L2" -v g="$GENOME_SIZE" '
    BEGIN {
      if (g>0) printf "%.4f", ((n1*l1)+(n2*l2))/g;
      else print "NA";
    }')

    echo -e "${RUN}_theoretical_depth\t${DEPTH}\tNA\tNA" >> "$SUMMARY"
    echo "[INFO] $RUN profundidad teórica final = ${DEPTH}X"

    ########################################
    # LIMPIEZA
    ########################################

    rm -f "${RUN_RAW_DIR}/${RUN}/${RUN}.sra"
    rm -f "${RUN_RAW_DIR}/${RUN}_1.fastq"
    rm -f "${RUN_RAW_DIR}/${RUN}_2.fastq"

    echo "$RUN terminado"

done < "$SAMPLES_FILE"

############################################
# JUNTAR ARCHIVOS DE SUMMARY
############################################
awk 'FNR==1 && NR!=1 {next} {print}' $(find . -name "*_summary.stats") > todos_summary.stats