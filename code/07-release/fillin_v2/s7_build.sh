#!/bin/bash
# s7_build.sh : build the v2 coloc-ready table for one panel (array index = row of fillin_recipe.tsv)
set -eo pipefail
i=${SLURM_ARRAY_TASK_ID}; W=/scr1/users/gandalm/wen_fillin; E=/scr1/users/gandalm/envs/pncqc/bin
REL=/mnt/isilon/gandal_lab/shared/dev-brain-bulk/wen-science-2024; STG=$REL/_staging_v2/01-coloc-ready; mkdir -p $STG
L=$(awk -F'\t' -v i=$i 'NR==i+1' $W/recipe/fillin_recipe.tsv)
export q=$(echo "$L" | cut -f1) p=$(echo "$L" | cut -f2) g=$(echo "$L" | cut -f5) S=$(echo "$L" | cut -f6)
export B=$W/v2build/${q}_${p}; mkdir -p $B; export V1=$REL/01-coloc-ready/${q}_${p}.GRCh38.tsv.gz
export DEDUP=0; if [ $q = sqtl ] && { [ $p = female ] || [ $p = male ]; }; then DEDUP=1; fi
one_chr () {
  C=$1; set -eo pipefail
  [ -e $B/chr$C.part.done ] && return 0
  $E/bcftools view -S $S $W/genotypes/vcf/$g/chr$C.fillin.vcf.gz -Ou | $E/bcftools +fill-tags -Ou -- -t AF | $E/bcftools query -f '%ID\t%AF\n' > $B/chr$C.af
  $E/python $W/recipe/s7_fill.py $q $p $C 2>> $B/chr$C.log | LC_ALL=C sort -t$'\t' -k2,2n -S 1500M -T $B > $B/chr$C.fill.tsv
  # v1 rows for this chromosome (+ origin column); exact duplicate lines removed within each position block (sex sQTL only)
  $E/tabix $V1 $C | awk -F'\t' -v d=$DEDUP 'BEGIN{OFS="\t"} {if(d==1){if($2!=lp){delete s; lp=$2} if($0 in s){nd++; next} s[$0]=1} print $0"\tv1"} END{print nd+0 > "/dev/stderr"}' 2> $B/chr$C.v1dups \
     | tee >(cut -f1-21 | md5sum | cut -d' ' -f1 > $B/chr$C.v1out.md5) \
     | LC_ALL=C sort -m -t$'\t' -k2,2n - $B/chr$C.fill.tsv | $E/bgzip -c > $B/chr$C.part.bgz
  n1=$($E/bgzip -dc $B/chr$C.part.bgz | awk -F'\t' '$22=="v1"{a++} $22=="fillin"{b++} END{print a+0"\t"b+0}')
  printf "%s\t%s\t%s\t%s\t%s\n" $q $p $C "$n1" "$(cat $B/chr$C.v1dups)" > $B/chr$C.counts
  rm $B/chr$C.fill.tsv; touch $B/chr$C.part.done
}
export -f one_chr; export W E
seq 1 22 | xargs -P ${NPAR:-3} -I{} bash -c 'one_chr {}'
for C in $(seq 1 22); do [ -e $B/chr$C.part.done ] || { echo "chr$C missing"; exit 1; }; done
# header + parts -> table; tabix
set +o pipefail; H=$(zcat $V1 | head -1); set -o pipefail
printf '%s\torigin\n' "$H" | $E/bgzip -c > $B/header.bgz
OUT=$STG/${q}_${p}.GRCh38.tsv.gz
cat $B/header.bgz $(for C in $(seq 1 22); do echo $B/chr$C.part.bgz; done) > $OUT.tmp && mv $OUT.tmp $OUT
$E/tabix -f -s 1 -b 2 -e 2 -S 1 $OUT
cat $B/chr*.counts > $B/counts.tsv
rm $B/chr*.part.bgz
touch $B/BUILD.done
