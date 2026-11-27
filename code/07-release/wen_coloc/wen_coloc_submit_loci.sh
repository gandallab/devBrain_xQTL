#!/bin/bash
# wen_coloc_submit_loci.sh OUT TOOLS_DIR ACCOUNT PARTITION PYTHON SBATCH
# Submit the per-locus array in memory tiers by GWAS SNPs per window (LD memory grows with n^2), then the report job.
set -euo pipefail
OUT=$1; HERE=$2; ACC=$3; PART=$4; PY=$5; SB=$6
col=$(head -1 "$OUT/loci.tsv" | tr '\t' '\n' | grep -nx n_gwas_snps_ukb | cut -d: -f1 || true)
L6=; L12=; L20=
while IFS=$'\t' read -r idx n; do
  if   [ -z "$n" ] || [ "$n" -le 4000 ]; then L6="${L6:+$L6,}$idx"
  elif [ "$n" -le 6500 ]; then L12="${L12:+$L12,}$idx"
  else L20="${L20:+$L20,}$idx"; fi   # >6,500 SNPs: 24G (chr8 CSMD1, 7,529 SNPs, peaked above 12G)
done < <(awk -F'\t' -v c="${col:-0}" 'NR>1{print NR-1 "\t" (c>0 ? $c : "")}' "$OUT/loci.tsv")
DEP=""
for tier in "6G:$L6" "12G:$L12" "24G:$L20"; do
  mem=${tier%%:*}; list=${tier#*:}
  [ -n "$list" ] || continue
  J=$($SB --parsable --job-name=wen_coloc_loci --account=$ACC --partition=$PART --cpus-per-task=1 --mem=$mem --time=24:00:00 \
       --array=$list --output=$OUT/logs/locus_%a.log $HERE/wen_coloc_locus_task.sh $OUT $HERE)
  echo "submitted locus array $J (mem $mem): $(echo $list | tr ',' '\n' | wc -l | tr -d ' ') loci"
  DEP="${DEP:+$DEP:}$J"
done
$SB --job-name=wen_coloc_report --account=$ACC --partition=$PART --cpus-per-task=1 --mem=4G --time=01:00:00 \
    --dependency=afterany:$DEP --output=$OUT/logs/stage3_%j.log --wrap="$PY $HERE/wen_coloc_aggregate.py $OUT" >/dev/null
