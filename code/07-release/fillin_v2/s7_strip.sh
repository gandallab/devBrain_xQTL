#!/bin/bash
# drop the trailing `origin` column from one staged v2 table (array index = recipe row); md5-verified, then tabix
set -eo pipefail
i=${SLURM_ARRAY_TASK_ID}; W=/scr1/users/gandalm/wen_fillin; E=/scr1/users/gandalm/envs/pncqc/bin
STG=/mnt/isilon/gandal_lab/shared/dev-brain-bulk/wen-science-2024/_staging_v2/01-coloc-ready
L=$(awk -F'\t' -v i=$i 'NR==i+1' $W/recipe/fillin_recipe.tsv); q=$(echo "$L" | cut -f1); p=$(echo "$L" | cut -f2)
F=$STG/${q}_${p}.GRCh38.tsv.gz; B=$W/v2build/${q}_${p}
nf=$($E/bgzip -dc $F 2>/dev/null | head -1 | awk -F'\t' '{print NF}' || true)
if [ "$nf" = 21 ]; then echo "already 21 columns"; exit 0; fi
$E/bgzip -dc $F | cut -f1-21 | tee >(md5sum | cut -d' ' -f1 > $B/strip.in.md5) | $E/bgzip -@3 -c > $F.tmp21
sleep 5
$E/bgzip -dc $F.tmp21 | md5sum | cut -d' ' -f1 > $B/strip.out.md5
cmp -s $B/strip.in.md5 $B/strip.out.md5 || { echo "MD5 MISMATCH"; exit 1; }
h=$($E/bgzip -dc $F.tmp21 | head -1 | awk -F'\t' '{print NF}' || true); [ "$h" = 21 ] || { echo "bad header $h"; exit 1; }
mv $F.tmp21 $F && $E/tabix -f -s 1 -b 2 -e 2 -S 1 $F
printf "%s\t%s\t%s\t%s\n" $q $p $(cat $B/strip.in.md5) $(cat $B/strip.out.md5) > $B/strip.done
cat $B/strip.done
