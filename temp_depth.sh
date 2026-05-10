#!/usr/bin/env bash
set -euo pipefail
set -x

QC_DIR="/data/tfm/C_albicans/QC_reads"
SAMPLES_FILE="/home/mhervas/TFM/Candida_albicans/samples.txt"
OUTFILE="depth_qc_alb.tsv"
GENOME_SIZE=14300000 

echo -e "sample\tn_R1\tmean_len_R1\tn_R2\tmean_len_R2\ttheoretical_depth" > "$OUTFILE"

sample_stats() {
  zcat "$1" | awk -v nreads=25000 '
    NR%4==2 {
      real_n++
      if (n < nreads) {
        n++
        L=length($0)
        t+=L
      }
    }
    END {
      if (n > 0) {
        m=t/n
        printf("%d\t%.6f\n", real_n, m)
      } else {
        printf("0\t0.000000\n")
      }
    }'
}

while IFS= read -r sample; do
  [[ -z "$sample" ]] && continue

  sample_dir="$QC_DIR/$sample"

  if [[ ! -d "$sample_dir" ]]; then
    echo "No existe el directorio para $sample: $sample_dir" >&2
    continue
  fi

  r1="$sample_dir/${sample}_QC.R1.fastq.gz"
  r2="$sample_dir/${sample}_QC.R2.fastq.gz"

  if [[ ! -s "$r1" ]]; then
    echo "Falta R1 para $sample: $r1" >&2
    continue
  fi

  if [[ ! -s "$r2" ]]; then
    echo "Falta R2 para $sample: $r2" >&2
    continue
  fi

  read -r n1 l1 < <(sample_stats "$r1")
  read -r n2 l2 < <(sample_stats "$r2")

  depth=$(awk -v n1="$n1" -v l1="$l1" -v n2="$n2" -v l2="$l2" -v g="$GENOME_SIZE" '
    BEGIN {
      if (g > 0) printf "%.4f", ((n1*l1)+(n2*l2))/g;
      else print "NA";
    }')

  echo -e "${sample}\t${n1}\t${l1}\t${n2}\t${l2}\t${depth}" >> "$OUTFILE"

done < "$SAMPLES_FILE"

echo "Hecho, tutto bene"