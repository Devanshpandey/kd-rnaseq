#!/bin/bash
#SBATCH -J kd_quant
#SBATCH -N 1 -n 1
#SBATCH -t 06:00:00
#SBATCH -o logs/%x_%j.log
source scripts/lib/common.sh
kd_activate
PAR=${KD_PAR:-4}; T=${KD_THREADS_PER_SAMPLE:-28}
awk -F'\t' 'NR>1 {print $1}' config/samples.tsv \
  | xargs -P "$PAR" -I{} bash scripts/lib/quant_one.sh {} "$T"
n=$(ls "$KD_QUANT"/*/quant.sf | wc -l)
[ "$n" -eq 12 ] || { echo "expected 12 quantified samples, have $n" >&2; exit 1; }
mkdir -p "$KD_RESULTS/qc"
multiqc -f -o "$KD_RESULTS/qc" "$KD_TRIM" "$KD_QUANT" > logs/multiqc_${SLURM_JOB_ID}.log 2>&1
echo "[$(date)] quantification complete"
