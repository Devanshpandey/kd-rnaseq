# Sourced at the top of every SLURM script.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?submit with sbatch from the repo root}"
[ -f config/paths.sh ] || { echo "not in the repo root: $PWD" >&2; exit 1; }
source config/paths.sh
mkdir -p "$KD_DATA" "$KD_FASTQ" "$KD_REF" "$KD_TRIM" "$KD_QUANT" "$KD_RESULTS"
echo "[$(date)] job ${SLURM_JOB_ID:-NA} ${SLURM_JOB_NAME:-NA} on $(hostname)"
