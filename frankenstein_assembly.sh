#!/usr/bin/env bash
set -euo pipefail
set -x

QC_DIR="/data/tfm/C_auris/QC_reads"

IND_DIR="${QC_DIR}/ind_QC"
SUB_DIR="${QC_DIR}/subsampl_QC"
MIX_DIR="${QC_DIR}/mix_QC"

mkdir -p "$SUB_DIR" "$MIX_DIR"

A="00809_SRR32156465"
B="01022_SRR32344501"

SEED=42

A_R1="${IND_DIR}/${A}_QC.R1.fastq.gz"
A_R2="${IND_DIR}/${A}_QC.R2.fastq.gz"

B_R1="${IND_DIR}/${B}_QC.R1.fastq.gz"
B_R2="${IND_DIR}/${B}_QC.R2.fastq.gz"

for f in "$A_R1" "$A_R2" "$B_R1" "$B_R2"; do
    [[ -s "$f" ]] || { echo "ERROR: falta $f" >&2; exit 1; }
done

subsample_pair() {
    local sample="$1"
    local r1="$2"
    local r2="$3"
    local depth_label="$4"
    local frac="$5"

    echo "Subsampleando ${sample} a ${depth_label} con fracción ${frac}"

    seqtk sample -s "$SEED" "$r1" "$frac" | gzip -c > "${SUB_DIR}/${sample}_${depth_label}.R1.fastq.gz"
    seqtk sample -s "$SEED" "$r2" "$frac" | gzip -c > "${SUB_DIR}/${sample}_${depth_label}.R2.fastq.gz"
}

subsample_pair "$A" "$A_R1" "$A_R2" "200X" 0.743881
subsample_pair "$A" "$A_R1" "$A_R2" "20X"  0.074388
subsample_pair "$A" "$A_R1" "$A_R2" "2X"   0.007439

subsample_pair "$B" "$B_R1" "$B_R2" "200X" 0.790738
subsample_pair "$B" "$B_R1" "$B_R2" "20X"  0.079074
subsample_pair "$B" "$B_R1" "$B_R2" "2X"   0.007907

make_mix() {
    local mix="$1"
    local a_depth="$2"
    local b_depth="$3"

    echo "Mezclando ${mix}"

    cat "${SUB_DIR}/${A}_${a_depth}.R1.fastq.gz" \
        "${SUB_DIR}/${B}_${b_depth}.R1.fastq.gz" \
        > "${MIX_DIR}/${mix}.R1.fastq.gz"

    cat "${SUB_DIR}/${A}_${a_depth}.R2.fastq.gz" \
        "${SUB_DIR}/${B}_${b_depth}.R2.fastq.gz" \
        > "${MIX_DIR}/${mix}.R2.fastq.gz"
}

make_mix "00809_200X__01022_200X" "200X" "200X"
make_mix "00809_20X__01022_200X"  "20X"  "200X"
make_mix "00809_2X__01022_200X"   "2X"   "200X"
make_mix "00809_200X__01022_20X"  "200X" "20X"
make_mix "00809_200X__01022_2X"   "200X" "2X"

echo "Listo"
echo "Subsamples en: $SUB_DIR"
echo "Mezclas en: $MIX_DIR"