#!/bin/bash
#SBATCH -J kd_env
#SBATCH -N 1 -n 1
#SBATCH -t 02:00:00
#SBATCH -o logs/%x_%j.log
source scripts/lib/common.sh
# conda 4.12's classic solver does not finish bioconda solves here; micromamba (static binary
# creates the env, conda activates it afterwards. MM and MAMBA_ROOT_PREFIX come from
# config/paths.local.sh.
: "${MM:?set MM (path to micromamba) in config/paths.local.sh}"
: "${MAMBA_ROOT_PREFIX:?set MAMBA_ROOT_PREFIX in config/paths.local.sh}"
export MAMBA_ROOT_PREFIX
[ -x "$MM" ] || { echo "micromamba not found at $MM" >&2; exit 1; }
"$MM" --version
if [ -x "$KD_ENV/bin/salmon" ] && [ -x "$KD_ENV/bin/Rscript" ]; then
    echo "$KD_ENV already built; skipping create"
else
    [ -e "$KD_ENV" ] && { echo "removing incomplete $KD_ENV"; rm -rf "$KD_ENV"; }
    "$MM" create -y -p "$KD_ENV" -f envs/environment.yml
fi
kd_activate
salmon --version; fastp --version
# conda-forge numpy needs x86-64-v2, which the vm-small virtual CPUs do not advertise. MultiQC
# is only called in 03_quant on a bare-metal node, so a failure here is reported, not fatal.
multiqc --version || echo "NOTE: multiqc cannot start on $(hostname) (numpy CPU baseline); it runs on $KD_PART_BIG in 03_quant"
Rscript -e 'for (p in c("DESeq2","tximport","apeglm","fgsea","data.table","jsonlite","testthat")) cat(p, as.character(packageVersion(p)), "\n")'
