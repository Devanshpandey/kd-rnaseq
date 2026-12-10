# Sourced by every script. Site-specific values (cluster paths, SLURM account) live in
# config/paths.local.sh, which is not tracked: copy config/paths.local.sh.example and edit it.
# Any variable can also be set in the environment before sourcing.
_kd_here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
[ -f "$_kd_here/paths.local.sh" ] && source "$_kd_here/paths.local.sh"
: "${KD_CODE:?set KD_CODE (repo location on the cluster) in config/paths.local.sh}"
: "${KD_DATA:?set KD_DATA (scratch directory for data and results) in config/paths.local.sh}"
: "${KD_ENV:?set KD_ENV (conda environment prefix) in config/paths.local.sh}"
: "${CONDA_BASE:?set CONDA_BASE (conda installation) in config/paths.local.sh}"
: "${KD_ACCOUNT:?set KD_ACCOUNT (SLURM account) in config/paths.local.sh}"
export KD_CODE KD_DATA KD_ENV CONDA_BASE KD_ACCOUNT
export KD_FASTQ=$KD_DATA/fastq
export KD_REF=$KD_DATA/reference
export KD_TRIM=$KD_DATA/trimmed
export KD_QUANT=$KD_DATA/salmon
export KD_RESULTS=$KD_DATA/results
export GENCODE_RELEASE=47
export MSIGDB_RELEASE=2024.1.Hs

kd_activate() {
    # conda's activate scripts reference unset variables, so lift -u around activation
    [ -f "$CONDA_BASE/etc/profile.d/conda.sh" ] || { echo "conda not found at $CONDA_BASE" >&2; return 1; }
    set +u
    source "$CONDA_BASE/etc/profile.d/conda.sh"
    conda activate "$KD_ENV" || { set -u; return 1; }
    set -u
    # the default gcc module's libstdc++ shadows the env's newer one, so the env's lib/ goes first
    export LD_LIBRARY_PATH="$CONDA_PREFIX/lib:${LD_LIBRARY_PATH:-}"
}

# SLURM settings used by scripts/run_all.sh
export KD_PART_SMALL=${KD_PART_SMALL:-vm-small}
export KD_PART_BIG=${KD_PART_BIG:-normal}
