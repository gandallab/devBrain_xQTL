#!/bin/bash
# step 5: genome-wide fill-in FastQTL nominal pass; one panel per array task, chromosomes in series (resumable)
set -eo pipefail
i=${SLURM_ARRAY_TASK_ID}
W=/scr1/users/gandalm/wen_fillin
L=$(awk -F'\t' -v i=$i 'NR==i+1' $W/recipe/fillin_recipe.tsv)
q=$(echo "$L" | cut -f1); p=$(echo "$L" | cut -f2); g=$(echo "$L" | cut -f5)
S=$(echo "$L" | cut -f6); B=$(echo "$L" | cut -f7); CV=$(echo "$L" | cut -f8); build=$(echo "$L" | cut -f9)
O=$W/nominal/${q}_${p}; mkdir -p $O
WIN=1e6; SEXFILT=0
# sex-specific sQTL: plain 1 Mb window reproduces the v1 pair set (chr22 gate)
for C in $(seq 1 22); do
  [ -e $O/chr$C.done ] && continue
  V=$W/genotypes/vcf/$g/chr$C.fillin.vcf.gz
  $W/bin/fastQTL.$build.static --vcf $V --bed $B --cov $CV --include-samples $S --region $C \
     --window $WIN --normal --seed 123 --out $O/chr$C.raw.txt.gz --log $O/chr$C.log > /dev/null 2>&1
  if [ $SEXFILT = 1 ]; then
    # v1 sex-specific sQTL window (wholeIntron pipeline): |variant - intron start| <= 1 Mb (rule from the chr22 gate)
    zcat $O/chr$C.raw.txt.gz | awk '{d=$3; if (d<0) d=-d; if (d<=1000000) print}' | gzip -c > $O/chr$C.nominal.txt.gz
    rm $O/chr$C.raw.txt.gz
  else
    mv $O/chr$C.raw.txt.gz $O/chr$C.nominal.txt.gz
  fi
  n=$(zcat $O/chr$C.nominal.txt.gz | wc -l)
  printf "%s\t%s\t%s\t%s\n" $q $p $C $n > $O/chr$C.done
done
cat $O/chr*.done > $O/ALL.done
