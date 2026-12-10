#!/bin/bash
# quant_one.sh <sample> <threads>: fastp per lane, then one Salmon run over all lanes of the sample.
set -euo pipefail
s=$1; T=${2:-16}
source config/paths.sh
mapfile -t runs < <(awk -F'\t' -v s="$s" 'NR>1 && $1==s && $3==1 {print $2}' config/runs.tsv)
[ "${#runs[@]}" -ge 1 ] || { echo "no runs for sample $s" >&2; exit 1; }
r1=(); r2=()
for r in "${runs[@]}"; do
    in1=$KD_FASTQ/${r}_1.fastq.gz; in2=$KD_FASTQ/${r}_2.fastq.gz
    [ -s "$in1" ] && [ -s "$in2" ] || { echo "missing FASTQ for $r" >&2; exit 1; }
    o1=$KD_TRIM/${r}_1.fq.gz; o2=$KD_TRIM/${r}_2.fq.gz
    fastp -i "$in1" -I "$in2" -o "$o1" -O "$o2" --detect_adapter_for_pe \
          -w "$(( T < 16 ? T : 16 ))" -j "$KD_TRIM/${r}.fastp.json" -h "$KD_TRIM/${r}.fastp.html" \
          2> "$KD_TRIM/${r}.fastp.log"
    r1+=("$o1"); r2+=("$o2")
done
rm -rf "$KD_QUANT/$s"
salmon quant -i "$KD_REF/salmon_index" -l A -1 "${r1[@]}" -2 "${r2[@]}" \
       --validateMappings --gcBias --seqBias -p "$T" -o "$KD_QUANT/$s" 2> "$KD_QUANT/$s.salmon.log"
[ -s "$KD_QUANT/$s/quant.sf" ] || { echo "no quant.sf for $s" >&2; exit 1; }
echo "done $s (${#runs[@]} lanes)"
