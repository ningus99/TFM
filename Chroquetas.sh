#!/usr/bin/env bash
set -euo pipefail
set -x

BASE_DIR="/data/tfm/C_auris/genomes/2x2_assemblies/00809x01022"
SAMPLES="/home/mhervas/TFM/Candida_auris/samples_2x2.txt"
OUTPUT_BASE="/data/tfm/C_auris/Chroquetas/2x2_assemblies"
SPECIES="Candidozyma_auris"

mkdir -p "$OUTPUT_BASE"

while IFS= read -r sample; do
    [ -z "$sample" ] && continue
    [[ "$sample" =~ ^# ]] && continue

    genome="$BASE_DIR/${sample}/assembly/spades/contigs.fasta"
    [ -f "$genome" ] || { echo "ERROR: no existe el genoma para $sample" >&2; exit 1; }
    outdir="$OUTPUT_BASE/${sample}_ChroQueTas"
    logfile="$OUTPUT_BASE/${sample}.log"


    echo "Procesando $sample..."

    ChroQueTas.sh \
        -g "$genome" \
        -s "$SPECIES" \
        -o "$outdir" \
        > "$logfile" 2>&1

done < "$SAMPLES"

echo "Terminado."
