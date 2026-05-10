#!/usr/bin/env bash
set -euo pipefail
set -x

BASE_DIR="/home/mhervas/TFM/Candida_auris"
SAMPLES_FILE="${BASE_DIR}/samples_2x2_1.txt"
LOG_DIR="${BASE_DIR}/logs"

DATA_DIR="/data/tfm/C_auris"
QC_DIR="${DATA_DIR}/QC_reads/mix_QC"
ALIGN_DIR="${DATA_DIR}/alignments/2x2_alignments/00220x00443"

REF="/home/mhervas/TFM/databases/C_auris/C_auris_B8441_V3.fa"

mkdir -p "$ALIGN_DIR" "$LOG_DIR"

ALIGN_SUMMARY="${ALIGN_DIR}/alignment_summary.tsv"
COV_SUMMARY="${ALIGN_DIR}/coverage_summary.tsv"

########################################
# INICIAR SUMMARIES
########################################

if [ ! -f "$ALIGN_SUMMARY" ]; then
    echo -e "sample\ttotal_reads\tprimary_reads\tmapped_reads\tmapped_pct\tproperly_paired\tproperly_paired_pct\tsingletons\tsingletons_pct\tsupplementary" > "$ALIGN_SUMMARY"
fi

if [ ! -f "$COV_SUMMARY" ]; then
    echo -e "sample\tchromosome\tmean_coverage" > "$COV_SUMMARY"
fi

########################################
# FUNCIONES
########################################

parse_flagstat_summary() {
    local file="$1"

    awk '
    /in total/ && total=="" { total=$1 }
    /primary$/ && primary=="" { primary=$1 }
    /supplementary/ && supp=="" { supp=$1 }
    /mapped \(/ && mapped=="" {
        mapped=$1
        split($0,a,"[()]")
        gsub(/ /,"",a[2])
        split(a[2],b,"%")
        mapped_pct=b[1]
    }
    /properly paired \(/ && proper=="" {
        proper=$1
        split($0,a,"[()]")
        gsub(/ /,"",a[2])
        split(a[2],b,"%")
        proper_pct=b[1]
    }
    /singletons \(/ && single=="" {
        single=$1
        split($0,a,"[()]")
        gsub(/ /,"",a[2])
        split(a[2],b,"%")
        single_pct=b[1]
    }
    END {
        if(total=="") total=0
        if(primary=="") primary=0
        if(mapped=="") mapped=0
        if(mapped_pct=="") mapped_pct=0
        if(proper=="") proper=0
        if(proper_pct=="") proper_pct=0
        if(single=="") single=0
        if(single_pct=="") single_pct=0
        if(supp=="") supp=0

        printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n",
               total, primary, mapped, mapped_pct,
               proper, proper_pct, single, single_pct, supp
    }' "$file"
}

########################################
# PIPELINE DE ALINEAMIENTO
########################################

while IFS= read -r RUN; do

    RUN=$(echo "$RUN" | tr -d '\r')
    [[ -z "$RUN" ]] && continue

    echo "Procesando alineamiento de $RUN"

    RUN_QC_DIR="${QC_DIR}/${RUN}"
    RUN_ALIGN_DIR="${ALIGN_DIR}/${RUN}"

    mkdir -p "$RUN_ALIGN_DIR"

    R1="${RUN_QC_DIR}/${RUN}_QC.R1.fastq.gz"
    R2="${RUN_QC_DIR}/${RUN}_QC.R2.fastq.gz"

    SORTED_BAM="${RUN_ALIGN_DIR}/${RUN}.sorted.bam"
    FLAGSTAT="${RUN_ALIGN_DIR}/${RUN}.flagstat.txt"
    COV_FILE="${RUN_ALIGN_DIR}/${RUN}.coverage.tsv"

    [ -d "$RUN_QC_DIR" ] || { echo "ERROR: no existe el directorio $RUN_QC_DIR"; continue; }
    [ -s "$R1" ] || { echo "ERROR: falta $R1"; continue; }
    [ -s "$R2" ] || { echo "ERROR: falta $R2"; continue; }

    ########################################
    # ALINEAMIENTO + CONVERSIÓN + ORDENACIÓN
    ########################################

    bwa mem \
        -t 2 \
        -R "@RG\tID:${RUN}\tSM:${RUN}\tPL:ILLUMINA" \
        "$REF" \
        "$R1" "$R2" \
        2> "${LOG_DIR}/${RUN}.bwa_mem.log" | \
    samtools view \
        -@ 1 \
        -b - | \
    samtools sort \
        -@ 2 \
        -o "$SORTED_BAM" \
        - \
        2> "${LOG_DIR}/${RUN}.samtools_sort.log"

    ########################################
    # INDEXACIÓN
    ########################################

    samtools index "$SORTED_BAM" \
        2> "${LOG_DIR}/${RUN}.samtools_index.log"

    ########################################
    # MÉTRICAS
    ########################################

    samtools flagstat "$SORTED_BAM" \
        > "$FLAGSTAT" \
        2> "${LOG_DIR}/${RUN}.flagstat.log"

    read -r TOTAL PRIMARY MAPPED MAPPED_PCT PROPER PROPER_PCT SINGLE SINGLE_PCT SUPP < <(parse_flagstat_summary "$FLAGSTAT")

    echo -e "${RUN}\t${TOTAL}\t${PRIMARY}\t${MAPPED}\t${MAPPED_PCT}\t${PROPER}\t${PROPER_PCT}\t${SINGLE}\t${SINGLE_PCT}\t${SUPP}" >> "$ALIGN_SUMMARY"

    ########################################
    # COBERTURA POR CROMOSOMA
    ########################################

    echo -e "sample\tchromosome\tmean_coverage" > "$COV_FILE"

    samtools depth -a "$SORTED_BAM" | \
    awk -v sample="$RUN" '
    {
        cov[$1] += $3
        n[$1]++
    }
    END {
        for (chr in cov) {
            mean = (n[chr] > 0 ? cov[chr] / n[chr] : 0)
            printf "%s\t%s\t%.6f\n", sample, chr, mean
        }
    }' | sort -k2,2 >> "$COV_FILE"

    tail -n +2 "$COV_FILE" >> "$COV_SUMMARY"

    echo "$RUN alineado correctamente"

done < "$SAMPLES_FILE"