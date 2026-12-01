#!/bin/bash
# merge fill-in variants into the release in-sample LD panels (00_restricted/ld_genotypes) via VCF; output to staging
set -eo pipefail
g=$1; W=/scr1/users/gandalm/wen_fillin; E=/scr1/users/gandalm/envs/pncqc/bin
REL=/mnt/isilon/gandal_lab/shared/dev-brain-bulk/wen-science-2024; OUT=$REL/_staging_v2/00_restricted/ld_genotypes; mkdir -p $OUT
T=$W/v2build/ld_$g; mkdir -p $T; cd $T; rm -f v1s.* fills.* mlist.txt
V1=$REL/00_restricted/ld_genotypes/$g
grep -v '^#' $V1.psam | cut -f1 > order.txt
for C in $(seq 1 22); do
  $E/plink2 --pfile $V1 --chr $C --export vcf bgz id-paste=iid --out v1_$C --silent
  $E/bcftools index -f -t v1_$C.vcf.gz
  $E/bcftools view -S order.txt $W/genotypes/vcf/$g/chr$C.fillin.vcf.gz | awk 'BEGIN{OFS="\t"} /^#/{print; next} {sub(/^chr/,"",$3); print}' | $E/bgzip -c > f_$C.vcf.gz
  $E/bcftools index -f -t f_$C.vcf.gz
  $E/bcftools concat -a -Oz -o m_$C.vcf.gz v1_$C.vcf.gz f_$C.vcf.gz
  rm v1_$C.vcf.gz* f_$C.vcf.gz*
done
$E/bcftools concat -Oz -o merged.vcf.gz $(for C in $(seq 1 22); do echo m_$C.vcf.gz; done); rm m_*.vcf.gz
$E/plink2 --vcf merged.vcf.gz --make-pgen --out $OUT/$g --silent
rm merged.vcf.gz
n1=$(grep -vc '^#' $V1.pvar); n3=$(grep -vc '^#' $OUT/$g.pvar); n2=$(cat $W/genotypes/qc/chr*/fillin_sites_$g.tsv | grep -vc '^chrom')
d=$(grep -v '^#' $OUT/$g.pvar | cut -f3 | sort | uniq -d | wc -l)
same=$(cmp -s <(grep -v '^#' $V1.psam | cut -f1) <(grep -v '^#' $OUT/$g.psam | cut -f1) && echo True || echo False)
printf "group\tv1_variants\tfillin_variants\tv2_variants\tdup_ids\tsamples\tsample_order_equal\n%s\t%s\t%s\t%s\t%s\t%s\t%s\n" $g $n1 $n2 $n3 $d $(grep -vc '^#' $OUT/$g.psam) $same > $T/ld_check.tsv
cat $T/ld_check.tsv
