#!/usr/bin/env bash
set -euo pipefail
set -x

############################
# CONFIG
############################

PROJECT_DIR="/data/tfm/C_auris"
QC_DIR="${PROJECT_DIR}/QC_reads/mix_QC"
GENOMES_DIR="${PROJECT_DIR}/genomes/2x2_assemblies/00809x01022"

SAMPLES_FILE="/home/mhervas/TFM/Candida_auris/samples_2x2.txt"

THREADS=8
MEMORY_GB=256

KRAKEN2_DB="/data/databases/kraken2/k2_pluspfp_20240112"
TAXONKIT_DB="/data/databases/TaxonKit/taxdump_2025-08-13"
BUSCO_LINEAGE="/home/mhervas/TFM/databases/busco/busco_downloads/lineages/saccharomycetes_odb12"

# CAMBIA ESTO
REF_GENOME="/home/mhervas/TFM/databases/C_auris/C_auris_B8441_V3.fa"

MIN_CONTIG_LEN=1000

RUN_KRAKEN=1
RUN_QUAST=1
RUN_BUSCO=1
RUN_REF_ALIGN=1

############################
# SUMMARIES
############################

mkdir -p "${GENOMES_DIR}"

ASSEMBLY_SUMMARY="${GENOMES_DIR}/assembly_metrics_summary.tsv"
K2_COMPLETE="${GENOMES_DIR}/k2_taxonkit_complete.tsv"
K2_SUMMARY="${GENOMES_DIR}/k2_taxonkit_summary.tsv"

echo -e "sample\tcontigs\tN50\ttotal_length\tGC_percent\tbusco_C\tbusco_S\tbusco_D\tbusco_F\tbusco_M\tpct_aligned_ref\tassembly_fasta" > "${ASSEMBLY_SUMMARY}"
echo -e "sample\tpercentage\treads\treads_direct\trank\ttaxid\tname\tlineage" > "${K2_COMPLETE}"
echo -e "sample\tpercent_unclassified\ttop_taxid\ttop_taxon_name\tpercent_top_taxon" > "${K2_SUMMARY}"

############################
# FUNCTIONS
############################

log() {
    echo "[$(date '+%F %T')] $*"
}

require_file() {
    local f="$1"
    [[ -f "$f" ]] || { echo "ERROR: no existe $f" >&2; exit 1; }
}

extract_quast_metric() {
    local report="$1"
    local pattern="$2"
    grep -P "$pattern" "$report" | tail -n 1 | awk -F'\t' '{print $2}'
}

parse_busco_summary() {
    local busco_summary="$1"

    if [[ ! -f "$busco_summary" ]]; then
        echo -e "NA\tNA\tNA\tNA\tNA"
        return 0
    fi

    local line
    line=$(grep -E "C:[0-9.]+%" "$busco_summary" | head -n 1 || true)

    if [[ -z "$line" ]]; then
        echo -e "NA\tNA\tNA\tNA\tNA"
        return 0
    fi

    local C S D F M
    C=$(echo "$line" | grep -o "C:[0-9.]\+%" | cut -d: -f2 | tr -d '%' || true)
    S=$(echo "$line" | grep -o "S:[0-9.]\+%" | cut -d: -f2 | tr -d '%' || true)
    D=$(echo "$line" | grep -o "D:[0-9.]\+%" | cut -d: -f2 | tr -d '%' || true)
    F=$(echo "$line" | grep -o "F:[0-9.]\+%" | cut -d: -f2 | tr -d '%' || true)
    M=$(echo "$line" | grep -o "M:[0-9.]\+%" | cut -d: -f2 | tr -d '%' || true)

    echo -e "${C:-NA}\t${S:-NA}\t${D:-NA}\t${F:-NA}\t${M:-NA}"
}

run_spades() {
    local sample="$1"
    local r1="$2"
    local r2="$3"
    local outdir="$4"

    mkdir -p "$outdir"

    if [[ -s "${outdir}/contigs.fasta" ]]; then
        log "SPAdes ya existe para ${sample}, salto"
        return 0
    fi

    log "SPAdes: ${sample}"
    spades.py \
        -1 "$r1" \
        -2 "$r2" \
        -o "$outdir" \
        -t "$THREADS" \
        -m "$MEMORY_GB" \
        -k 21,33,55,77,99,121
}

filter_contigs() {
    local sample="$1"
    local input_fasta="$2"
    local output_fasta="$3"

    if [[ -s "$output_fasta" ]]; then
        log "Contigs filtrados ya existen para ${sample}, salto"
        return 0
    fi

    log "Filtrando contigs >= ${MIN_CONTIG_LEN} bp: ${sample}"

    seqkit seq \
        -m "$MIN_CONTIG_LEN" \
        "$input_fasta" \
        > "$output_fasta"
}

run_quast() {
    local sample="$1"
    local fasta="$2"
    local outdir="$3"

    mkdir -p "$outdir"

    if [[ -s "${outdir}/report.tsv" ]]; then
        log "QUAST ya existe para ${sample}, salto"
        return 0
    fi

    log "QUAST: ${sample}"
    quast.py "$fasta" -o "$outdir" -t "$THREADS"
}

run_busco() {
    local sample="$1"
    local fasta="$2"
    local outdir="$3"

    mkdir -p "$outdir"

    if find "$outdir" -name "short_summary*.txt" | grep -q .; then
        log "BUSCO ya existe para ${sample}, salto"
        return 0
    fi

    log "BUSCO: ${sample}"
    busco \
        -i "$fasta" \
        -l "$BUSCO_LINEAGE" \
        -m genome \
        -o "$sample" \
        --out_path "$outdir" \
        -c "$THREADS"
}

compute_alignment_rate() {
    local sample="$1"
    local fasta="$2"
    local outdir="$3"

    mkdir -p "$outdir"

    local paf="${outdir}/${sample}.ref_alignment.paf"
    local stats="${outdir}/${sample}.ref_alignment_stats.tsv"

    if [[ ! -s "$paf" ]]; then
        log "Alineando contigs filtrados contra referencia: ${sample}"
        minimap2 \
            -x asm5 \
            -t "$THREADS" \
            "$REF_GENOME" \
            "$fasta" \
            > "$paf"
    else
        log "Alineamiento contra referencia ya existe para ${sample}, salto"
    fi

    local total_bp aligned_bp pct

    total_bp=$(seqkit stats -T "$fasta" | awk 'NR==2 {print $5}' | tr -d ',')
    aligned_bp=$(awk '{sum += $11} END{print sum+0}' "$paf")

    if [[ "$total_bp" -gt 0 ]]; then
        pct=$(awk -v a="$aligned_bp" -v t="$total_bp" 'BEGIN{printf "%.2f", (a/t)*100}')
    else
        pct="NA"
    fi

    echo -e "sample\ttotal_contig_bp\taligned_bp\tpct_aligned_ref" > "$stats"
    echo -e "${sample}\t${total_bp}\t${aligned_bp}\t${pct}" >> "$stats"

    echo "$pct"
}

run_kraken_taxonkit() {
    local sample="$1"
    local fasta="$2"
    local sample_dir="$3"

    local k2_dir="${sample_dir}/identification/k2_results"
    local tk_dir="${sample_dir}/identification/taxonkit_results"

    mkdir -p "$k2_dir" "$tk_dir"

    local report="${k2_dir}/${sample}_rkraken.txt"
    local output="${k2_dir}/${sample}_kraken_output.txt"
    local enriched="${tk_dir}/${sample}_kraken2_taxonkit.tsv"

    if [[ ! -s "$report" ]]; then
        log "Kraken2 sobre contigs filtrados: ${sample}"
        kraken2 \
            --db "$KRAKEN2_DB" \
            --threads "$THREADS" \
            --report "$report" \
            --output "$output" \
            "$fasta"
    else
        log "Kraken2 ya existe para ${sample}, salto"
    fi

    log "TaxonKit: ${sample}"

    awk -F"\t" 'BEGIN{OFS="\t"} {gsub(/^[ \t]+|[ \t]+$/, "", $6); print}' "$report" | \
    paste - <(cut -f5 "$report" | taxonkit --data-dir "$TAXONKIT_DB" lineage | awk -F"\t" '{print ($2==""? "-": $2)}') \
    > "$enriched"

    awk -v s="$sample" 'BEGIN{OFS="\t"} {print s, $0}' "$enriched" >> "$K2_COMPLETE"

    local unclassified
    unclassified=$(awk -F'\t' '$5 == 0 {print $1; exit}' "$report" || true)
    [[ -z "$unclassified" ]] && unclassified=0

    local top_line top_taxid top_pct top_name
    top_line=$(awk -F'\t' '
    BEGIN {OFS="\t"}
    $4=="S" && $5!=0 {
        name=$6
        gsub(/^[ \t]+|[ \t]+$/, "", name)
        print $5, $1, name
    }' "$report" | sort -k2,2nr | head -n1 || true)

    if [[ -n "$top_line" ]]; then
        top_taxid=$(echo "$top_line" | cut -f1)
        top_pct=$(echo "$top_line" | cut -f2)
        top_name=$(echo "$top_line" | cut -f3- | sed 's/^[[:space:]]*//')
    else
        top_taxid="NA"
        top_pct="NA"
        top_name="NA"
    fi

    echo -e "${sample}\t${unclassified}\t${top_taxid}\t${top_name}\t${top_pct}" >> "$K2_SUMMARY"
}

############################
# MAIN
############################

require_file "$SAMPLES_FILE"

if [[ "$RUN_REF_ALIGN" -eq 1 ]]; then
    require_file "$REF_GENOME"
fi

while IFS= read -r sample || [[ -n "$sample" ]]; do
    [[ -z "$sample" ]] && continue
    [[ "$sample" =~ ^# ]] && continue

    log "Procesando muestra: ${sample}"

    sample_qc_dir="${QC_DIR}/${sample}"
    sample_genome_dir="${GENOMES_DIR}/${sample}"

    r1="${sample_qc_dir}/${sample}_QC.R1.fastq.gz"
    r2="${sample_qc_dir}/${sample}_QC.R2.fastq.gz"

    require_file "$r1"
    require_file "$r2"

    assembly_dir="${sample_genome_dir}/assembly/spades"
    qc_dir="${sample_genome_dir}/QC"

    mkdir -p "$assembly_dir" "$qc_dir"

    run_spades "$sample" "$r1" "$r2" "$assembly_dir"

    fasta="${assembly_dir}/contigs.fasta"
    require_file "$fasta"

    filtered_fasta="${assembly_dir}/contigs_filtered.fasta"
    filter_contigs "$sample" "$fasta" "$filtered_fasta"
    require_file "$filtered_fasta"

    if [[ "$RUN_QUAST" -eq 1 ]]; then
        run_quast "$sample" "$filtered_fasta" "${qc_dir}/quast_results"
    fi

    if [[ "$RUN_BUSCO" -eq 1 ]]; then
        run_busco "$sample" "$filtered_fasta" "${qc_dir}/busco_results"
    fi

    pct_aligned="NA"
    if [[ "$RUN_REF_ALIGN" -eq 1 ]]; then
        pct_aligned=$(compute_alignment_rate "$sample" "$filtered_fasta" "${qc_dir}/reference_alignment")
    fi

    if [[ "$RUN_KRAKEN" -eq 1 ]]; then
        run_kraken_taxonkit "$sample" "$filtered_fasta" "$sample_genome_dir"
    fi

    quast_report="${qc_dir}/quast_results/report.tsv"
    busco_summary=$(find "${qc_dir}/busco_results" -name "short_summary*.txt" | head -n 1 || true)

    if [[ -f "$quast_report" ]]; then
        contigs=$(extract_quast_metric "$quast_report" '^\# contigs\s*\(>= 0 bp\)')
        n50=$(extract_quast_metric "$quast_report" '^\s*N50\s*\t')
        total_length=$(extract_quast_metric "$quast_report" '^\s*Total length\s*\t')
        gc=$(extract_quast_metric "$quast_report" '^\s*GC\s*\(%\)\s*\t')
    else
        contigs="NA"
        n50="NA"
        total_length="NA"
        gc="NA"
    fi

    read -r busco_C busco_S busco_D busco_F busco_M < <(parse_busco_summary "${busco_summary:-}")

    echo -e "${sample}\t${contigs}\t${n50}\t${total_length}\t${gc}\t${busco_C}\t${busco_S}\t${busco_D}\t${busco_F}\t${busco_M}\t${pct_aligned}\t${filtered_fasta}" >> "$ASSEMBLY_SUMMARY"

done < "$SAMPLES_FILE"

log "Pipeline terminado"
log "Assembly summary: ${ASSEMBLY_SUMMARY}"
log "Kraken complete: ${K2_COMPLETE}"
log "Kraken summary: ${K2_SUMMARY}"