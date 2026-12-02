#!/bin/bash
# step 4: chr22 reproduction gate, one panel per array task (row of fillin_recipe.tsv)
set -eo pipefail
i=${SLURM_ARRAY_TASK_ID}
W=/scr1/users/gandalm/wen_fillin; E=/scr1/users/gandalm/envs/pncqc/bin
L=$(awk -F'\t' -v i=$i 'NR==i+1' $W/recipe/fillin_recipe.tsv)
q=$(echo "$L" | cut -f1); p=$(echo "$L" | cut -f2); g=$(echo "$L" | cut -f5)
S=$(echo "$L" | cut -f6); B=$(echo "$L" | cut -f7); CV=$(echo "$L" | cut -f8); build=$(echo "$L" | cut -f9)
O=$W/gate/${q}_${p}; mkdir -p $O
CHR=${CHR:-22}; VCF=${VCF:-$W/genotypes/vcf/$g/chr22.gate.vcf.gz}
$W/bin/fastQTL.$build.static --vcf $VCF --bed $B --cov $CV --include-samples $S \
   --region $CHR --window 1e6 --normal --seed 123 --out $O/chr$CHR.nominal.txt.gz --log $O/chr$CHR.fastqtl.log > $O/chr$CHR.stdout.txt 2>&1
$E/python $W/recipe/s4_compare.py $q $p $g $O
touch $O/gate.done
