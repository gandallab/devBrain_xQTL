#!/bin/bash
# wen_coloc_submit_loci.sh OUT TOOLS_DIR ACCOUNT PARTITION PYTHON SBATCH
# Submit the per-locus array in memory tiers by GWAS SNPs per window (LD memory grows with n^2), then the report job.
set -euo pipefail
OUT=$1; HERE=$2; ACC=$3; PART=$4; PY=$5; SB=$6
col=$(head -1 "$OUT/loci.tsv" | tr '\t' '\n' | grep -nx n_gwas_snps_ukb | cut -d: -f1 || true)
# Tiers measured on the release 2.0 tables (PGC3 SCZ, 221 loci; peak RSS max / longest run per tier):
#   <=3,000 SNPs 5.7G/3.8h -> 8G/12h; <=4,000 7.0G/16.0h -> 10G/36h; <=6,500 12.2G/19.1h -> 16G/48h; >6,500 15.7G -> 24G/48h
T8=; T10=; T16=; T24=
while IFS=$'\t' read -r idx n; do
  if   [ -z "$n" ] || [ "$n" -le 3000 ]; then T8="${T8:+$T8,}$idx"
  elif [ "$n" -le 4000 ]; then T10="${T10:+$T10,}$idx"
  elif [ "$n" -le 6500 ]; then T16="${T16:+$T16,}$idx"
  else T24="${T24:+$T24,}$idx"; fi
done < <(awk -F'\t' -v c="${col:-0}" 'NR>1{print NR-1 "\t" (c>0 ? $c : "")}' "$OUT/loci.tsv")
DEP=""
for tier in "8G:12:00:00:$T8" "10G:36:00:00:$T10" "16G:48:00:00:$T16" "24G:48:00:00:$T24"; do
  mem=${tier%%:*}; rest=${tier#*:}; tl=${rest%:*}; list=${rest##*:}
  [ -n "$list" ] || continue
  J=$("$SB" --parsable --job-name=wen_coloc_loci --account="$ACC" --partition="$PART" --cpus-per-task=1 --mem="$mem" --time="$tl" \
       --array="$list" --output="$OUT/logs/locus_%a.log" "$HERE/wen_coloc_locus_task.sh" "$OUT" "$HERE")
  echo "submitted locus array $J (mem $mem): $(echo $list | tr ',' '\n' | wc -l | tr -d ' ') loci"
  DEP="${DEP:+$DEP:}$J"
done
"$SB" --job-name=wen_coloc_report --account="$ACC" --partition="$PART" --cpus-per-task=1 --mem=4G --time=01:00:00 \
    --dependency=afterany:"$DEP" --output="$OUT/logs/stage3_%j.log" --wrap="$(printf '%q ' "$PY" "$HERE/wen_coloc_aggregate.py" "$OUT")" >/dev/null
