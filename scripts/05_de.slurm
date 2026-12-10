#!/bin/bash
#SBATCH -J kd_de
#SBATCH -N 1 -n 1
#SBATCH -t 02:00:00
#SBATCH -o logs/%x_%j.log
source scripts/lib/common.sh
kd_activate
export KD_CODE=$PWD
Rscript scripts/05_deseq2.R
Rscript scripts/06_pathways.R
mkdir -p results
rsync -a --exclude '*.html' "$KD_RESULTS"/ results/
echo "[$(date)] DE and pathway analysis complete; results copied to $PWD/results"
