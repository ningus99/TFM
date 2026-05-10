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

MIN_DP=20
MIN_AF=0.05
MIN_ALT_F=1
MIN_ALT_R=1
MIN_MAPQ=20
MIN_BASEQ=20

mkdir -p "$LOG_DIR"

samtools faidx "$REF"

while IFS= read -r RUN; do

    RUN=$(echo "$RUN" | tr -d '\r')
    [[ -z "$RUN" ]] && continue
    [[ "$RUN" =~ ^# ]] && continue

    echo "Procesando variantes custom de $RUN"

    RUN_ALIGN_DIR="${ALIGN_DIR}/${RUN}"
    SORTED_BAM="${RUN_ALIGN_DIR}/${RUN}.sorted.bam"

    CUSTOM_TSV="${RUN_ALIGN_DIR}/${RUN}.custom_variants.tsv"
    CUSTOM_VCF="${RUN_ALIGN_DIR}/${RUN}.custom_variants.vcf"
    CUSTOM_VCFGZ="${RUN_ALIGN_DIR}/${RUN}.custom_variants.vcf.gz"
    CSQ_VCF="${RUN_ALIGN_DIR}/${RUN}.custom_variants.csq.vcf.gz"
    VCF_TSV="${RUN_ALIGN_DIR}/${RUN}.custom_variants.csq.tsv"

    samtools mpileup \
        -f "$REF" \
        -q "$MIN_MAPQ" \
        -Q "$MIN_BASEQ" \
        "$SORTED_BAM" \
        2> "${LOG_DIR}/${RUN}.samtools_mpileup_custom.log" | \
    awk -v min_dp="$MIN_DP" \
        -v min_af="$MIN_AF" \
        -v min_alt_f="$MIN_ALT_F" \
        -v min_alt_r="$MIN_ALT_R" '
    BEGIN {
        OFS="\t"
        print "CHROM","POS","REF","ALT","DP","REF_COUNT","ALT_F","ALT_R","ALT_TOTAL","AF"
    }
    {
        chrom=$1
        pos=$2
        ref=toupper($3)
        dp=$4
        bases=$5

        b=bases; Af=gsub(/A/,"",b)
        b=bases; Ar=gsub(/a/,"",b)

        b=bases; Cf=gsub(/C/,"",b)
        b=bases; Cr=gsub(/c/,"",b)

        b=bases; Gf=gsub(/G/,"",b)
        b=bases; Gr=gsub(/g/,"",b)

        b=bases; Tf=gsub(/T/,"",b)
        b=bases; Tr=gsub(/t/,"",b)

        alt=Af+Ar
        refcount=dp-alt
        af=(dp>0 ? alt/dp : 0)
        if (ref!="A" && dp>=min_dp && af>=min_af && Af>=min_alt_f && Ar>=min_alt_r)
            print chrom,pos,ref,"A",dp,refcount,Af,Ar,alt,af

        alt=Cf+Cr
        refcount=dp-alt
        af=(dp>0 ? alt/dp : 0)
        if (ref!="C" && dp>=min_dp && af>=min_af && Cf>=min_alt_f && Cr>=min_alt_r)
            print chrom,pos,ref,"C",dp,refcount,Cf,Cr,alt,af

        alt=Gf+Gr
        refcount=dp-alt
        af=(dp>0 ? alt/dp : 0)
        if (ref!="G" && dp>=min_dp && af>=min_af && Gf>=min_alt_f && Gr>=min_alt_r)
            print chrom,pos,ref,"G",dp,refcount,Gf,Gr,alt,af

        alt=Tf+Tr
        refcount=dp-alt
        af=(dp>0 ? alt/dp : 0)
        if (ref!="T" && dp>=min_dp && af>=min_af && Tf>=min_alt_f && Tr>=min_alt_r)
            print chrom,pos,ref,"T",dp,refcount,Tf,Tr,alt,af
    }' > "$CUSTOM_TSV"

    {
        echo "##fileformat=VCFv4.2"
        echo "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total depth\">"
        echo "##INFO=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths REF,ALT\">"
        echo "##INFO=<ID=ADF,Number=1,Type=Integer,Description=\"ALT forward depth\">"
        echo "##INFO=<ID=ADR,Number=1,Type=Integer,Description=\"ALT reverse depth\">"
        echo "##INFO=<ID=AF,Number=1,Type=Float,Description=\"Allele frequency ALT/DP\">"
        echo -e "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"

        tail -n +2 "$CUSTOM_TSV" | \
        awk 'BEGIN{OFS="\t"} {
            print $1,$2,".",$3,$4,".","PASS","DP="$5";AD="$6","$9";ADF="$7";ADR="$8";AF="$10
        }'
    } > "$CUSTOM_VCF"

    bgzip -f "$CUSTOM_VCF"
    tabix -f -p vcf "$CUSTOM_VCFGZ"

    bcftools csq \
        --local-csq \
        -f "$REF" \
        -g "$GFF" \
        "$CUSTOM_VCFGZ" \
        -Oz \
        -o "$CSQ_VCF" \
        2> "${LOG_DIR}/${RUN}.bcftools_csq_custom.log"

    bcftools index -f "$CSQ_VCF"

    echo -e "CHROM\tPOS\tREF\tALT\tDP\tAD\tADF\tADR\tAF\tBCSQ" > "$VCF_TSV"

    bcftools query \
        -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/DP\t%INFO/AD\t%INFO/ADF\t%INFO/ADR\t%INFO/AF\t%BCSQ\n' \
        "$CSQ_VCF" \
        >> "$VCF_TSV"

    echo "$RUN variantes custom completadas"

done < "$SAMPLES_FILE"