#!/bin/bash
#SBATCH -J kd_download
#SBATCH -N 1 -n 1
#SBATCH -t 06:00:00
#SBATCH -o logs/%x_%j.log
source scripts/lib/common.sh
# FASTQ: 96 files, 32 GB, each checked against the ENA md5 pinned in config/runs.tsv
awk -F'\t' 'NR>1 {print $4, $5}' config/runs.tsv \
  | xargs -P 4 -n 2 bash -c 'bash scripts/lib/fetch_one.sh "$0" "$1" "'"$KD_FASTQ"'"' \
  || echo "some FASTQ files failed; see GAVE UP lines above" >&2
n=$(ls "$KD_FASTQ"/*.fastq.gz | wc -l)
[ "$n" -eq 96 ] || { echo "expected 96 FASTQ files, have $n" >&2; exit 1; }
# Reference and gene sets (no published md5 pinned here; sizes and sha256 are logged)
G=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_${GENCODE_RELEASE}
M=https://data.broadinstitute.org/gsea-msigdb/msigdb/release/${MSIGDB_RELEASE}
cd "$KD_REF"
for u in "$G/gencode.v${GENCODE_RELEASE}.transcripts.fa.gz" "$G/GRCh38.primary_assembly.genome.fa.gz" \
         "$M/h.all.v${MSIGDB_RELEASE}.symbols.gmt" "$M/c2.cp.reactome.v${MSIGDB_RELEASE}.symbols.gmt"; do
    f=$(basename "$u")
    [ -s "$f" ] && continue
    # ftp.ebi.ac.uk is intermittently unreachable from LS6: resume and retry, and fail loudly.
    got=0
    for attempt in 1 2 3 4 5 6; do
        if wget -q -c --tries=10 --waitretry=20 --timeout=60 --read-timeout=120 -O "$f.tmp" "$u"; then
            mv "$f.tmp" "$f"; got=1; break
        fi
        echo "WGET FAILED $f (attempt $attempt)" >&2; sleep 60
    done
    [ "$got" -eq 1 ] || { echo "GAVE UP $f" >&2; exit 1; }
done
gzip -t gencode.v${GENCODE_RELEASE}.transcripts.fa.gz GRCh38.primary_assembly.genome.fa.gz
sha256sum *.gz *.gmt | tee reference.sha256
echo "[$(date)] download complete"
