#!/bin/bash
# step 2: rebuild per-group variant QC of the Wen 2024 genotype pipeline, with genome REF/ALT kept
set -eo pipefail
C=${SLURM_ARRAY_TASK_ID}
W=/scr1/users/gandalm/wen_fillin
E=/scr1/users/gandalm/envs/pncqc/bin
M=/scr1/users/gandalm/wen_xqtl_audit/genotypes/merge.vcf.gz
T=$W/genotypes/qc/chr$C; mkdir -p $T; cd $T
if [ ! -s chr$C.gt.vcf.gz.csi ]; then
  # 654 samples, GT only (plink 1.9 reads GT; FastQTL would prefer DS if present), IDs chr:pos as the original pipeline
  $E/bcftools view -r chr$C -S $W/recipe/keep654_merge.txt $M -Ou \
   | $E/bcftools annotate -x INFO,^FORMAT/GT --set-id '%CHROM:%POS:%REF:%ALT' -Ob -o tmp.bcf
  $E/bcftools reheader -s $W/recipe/rename654.txt -o tmp2.bcf tmp.bcf
  $E/bcftools view tmp2.bcf -Oz -o chr$C.gt.vcf.gz --write-index
  rm tmp.bcf tmp2.bcf
fi
# plink 1.9 import, original-style ID chr:pos for duplicate detection
$E/bcftools annotate --set-id '%CHROM:%POS' chr$C.gt.vcf.gz -Oz -o chr$C.idpos.vcf.gz
$E/plink --vcf chr$C.idpos.vcf.gz --double-id --keep-allele-order --make-bed --out chr$C --silent
rm chr$C.idpos.vcf.gz
cut -f2 chr$C.bim | sort | uniq -d > dup.txt
for g in mixed eur amr afr; do
  K=""; [ $g != mixed ] && K="--keep $W/recipe/keep_$g.txt"
  $E/plink --bfile chr$C --keep-allele-order --exclude dup.txt $K --hwe 1e-6 --maf 0.01 --geno 0.05 --write-snplist --out pass_$g --silent
done
$E/python $W/recipe/s2_sites.py $C
rm chr$C.bed
touch $W/genotypes/qc/chr$C.done
