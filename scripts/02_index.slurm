#!/bin/bash
#SBATCH -J kd_index
#SBATCH -N 1 -n 1
#SBATCH -t 03:00:00
#SBATCH -o logs/%x_%j.log
source scripts/lib/common.sh
kd_activate
cd "$KD_REF"
TX=gencode.v${GENCODE_RELEASE}.transcripts.fa.gz
GENOME=GRCh38.primary_assembly.genome.fa.gz
# transcript -> gene map from the GENCODE FASTA headers: >ENST|ENSG|..|..|tx name|symbol|len|type|
zcat "$TX" | awk -F'|' 'BEGIN{OFS="\t"; print "tx","gene_id","symbol"} /^>/ {print substr($1,2), $2, $6}' > tx2gene.tsv
ntx=$(( $(wc -l < tx2gene.tsv) - 1 ))
[ "$ntx" -gt 200000 ] || { echo "tx2gene has only $ntx transcripts" >&2; exit 1; }
awk -F'\t' 'NR>1 && ($2 !~ /^ENSG/ || $3 == "")' tx2gene.tsv | head -1 | grep -q . \
  && { echo "malformed tx2gene rows" >&2; exit 1; }
# decoy-aware index: genome sequences are decoys
zcat "$GENOME" | grep '^>' | cut -d' ' -f1 | sed 's/^>//' > decoys.txt
cat "$TX" "$GENOME" > gentrome.fa.gz
rm -rf salmon_index
salmon index -t gentrome.fa.gz -d decoys.txt -i salmon_index -k 31 --gencode -p "${KD_THREADS:-48}"
rm -f gentrome.fa.gz
[ -s salmon_index/versionInfo.json ] || { echo "index build failed" >&2; exit 1; }
echo "[$(date)] index built: $ntx transcripts"
