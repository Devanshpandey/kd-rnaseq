#!/bin/bash
#SBATCH -J kd_spec
#SBATCH -N 1 -n 1
#SBATCH -t 01:00:00
#SBATCH -o logs/%x_%j.log
source scripts/lib/common.sh
kd_activate
export KD_CODE=$PWD
Rscript scripts/07_specificity.R
mkdir -p results
rsync -a --exclude '*.html' "$KD_RESULTS"/ results/
echo "[$(date)] specificity check complete; results copied to $PWD/results"
