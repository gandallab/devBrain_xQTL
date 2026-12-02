#!/bin/bash
set -eo pipefail
W=/scr1/users/gandalm/wen_fillin; P=/mnt/isilon/gandal_lab/globus/hoffman2_cindywen/isoform_twas; R=/mnt/isilon/gandal_lab/shared/dev-brain-bulk/wen-science-2024
for s in female male; do
  O=$W/gate/sqtl_$s; mkdir -p $O; x=${s:0:1}
  CV=$(awk -F'\t' -v p=$s '$1=="sqtl" && $2==p{print $8}' $W/recipe/fillin_recipe.tsv)
  [ -s $O/chr22.win2e6.nominal.txt.gz ] || $W/bin/fastQTL.delaneau.static --vcf $W/genotypes/vcf/mixed/chr22.gate.vcf.gz --bed $P/sqtl_new/data/lc.$x.bed.gz --cov $CV --include-samples $R/00_restricted/panel_samples/sqtl_$s.samples.txt --region 22 --window 2e6 --normal --seed 123 --out $O/chr22.win2e6.nominal.txt.gz --log $O/chr22.win2e6.log > /dev/null 2>&1
  mv $O/gate.tsv $O/gate.win1e6.tsv 2>/dev/null || true
  zcat $O/chr22.win2e6.nominal.txt.gz | awk '{d=$3; if (d<0) d=-d; if (d<=1000000) print}' | gzip -c > $O/chr22.nominal.txt.gz
  /scr1/users/gandalm/envs/pncqc/bin/python $W/recipe/s4_compare.py sqtl $s mixed $O
done
