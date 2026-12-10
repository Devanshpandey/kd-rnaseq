#!/bin/bash
# Submit the whole chain from the repo root:  bash scripts/run_all.sh [first_stage]
# Stages: env tests download index quant de. Each waits for the one before (afterok), so a
# failing test stops the chain before any real data are analysed.
set -euo pipefail
[ -f config/paths.sh ] || { echo "run from the repo root" >&2; exit 1; }
source config/paths.sh
mkdir -p logs
first=${1:-env}
submit() {  # submit <partition> <script> [dependency]; prints the job id
    local dep=(); [ -n "${3:-}" ] && dep=(--dependency="afterok:$3")
    # TACC prints a banner even with --parsable: the job id is the last all-digit line
    sbatch --parsable -A "$KD_ACCOUNT" -p "$1" "${dep[@]}" "$2" | grep -E '^[0-9]+$' | tail -1
}
stages=(env tests download index quant de); go=0; prev=""
for st in "${stages[@]}"; do
    [ "$st" = "$first" ] && go=1
    [ "$go" -eq 1 ] || continue
    case $st in
        env)      id=$(submit "$KD_PART_SMALL" scripts/00_env.slurm "$prev") ;;
        download) id=$(submit "$KD_PART_SMALL" scripts/01_download.slurm "$prev") ;;
        index)    id=$(submit "$KD_PART_BIG"   scripts/02_index.slurm "$prev") ;;
        quant)    id=$(submit "$KD_PART_BIG"   scripts/03_quant.slurm "$prev") ;;
        tests)    id=$(submit "$KD_PART_SMALL" scripts/04_tests.slurm "$prev") ;;
        de)       id=$(submit "$KD_PART_SMALL" scripts/05_de.slurm "$prev") ;;
    esac
    [ -n "$id" ] || { echo "submission of $st failed" >&2; exit 1; }
    echo "$st -> job $id"
    prev=$id
done
