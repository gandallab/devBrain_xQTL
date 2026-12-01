#!/bin/bash
# step 3: fill-in genotype VCFs (GRCh37 coords, genome REF/ALT, GT only) per genotype set
set -eo pipefail
C=${SLURM_ARRAY_TASK_ID}
W=/scr1/users/gandalm/wen_fillin; E=/scr1/users/gandalm/envs/pncqc/bin
FA=/mnt/isilon/gandal_lab/globus/hoffman2_shared/refGenomes/1000genomes/human_g1k_v37.fasta
Q=$W/genotypes/qc/chr$C
cut -d' ' -f2 $W/recipe/rename654.txt > $Q/samples_mixed.txt
for g in eur amr afr; do cut -d' ' -f1 $W/recipe/keep_$g.txt > $Q/samples_$g.txt; done
build () {  # $1 group  $2 site table  $3 output vcf.gz
  local g=$1 st=$2 o=$3
  awk -F'\t' 'NR>1{print "chr"$1"\t"$2}' $st > $st.reg
  awk -F'\t' 'NR>1{print $3}' $st > $st.ids
  $E/bcftools view -R $st.reg -S $Q/samples_$g.txt -i "ID=@$st.ids" $Q/chr$C.gt.vcf.gz \
    | $E/python $W/recipe/s3_rewrite.py $C $st \
    | $E/bcftools sort -T $Q/sorttmp_$g -Oz -o $o
  $E/bcftools index -t -f $o
  $E/bcftools +fixref $o -- -f $FA > $o.fixref.txt 2>&1 || true
}
for g in mixed eur amr afr; do
  mkdir -p $W/genotypes/vcf/$g
  build $g $Q/fillin_sites_$g.tsv $W/genotypes/vcf/$g/chr$C.fillin.vcf.gz
  if [ $C = 22 ]; then
    build $g $Q/control_sites_$g.tsv $W/genotypes/vcf/$g/chr22.control.vcf.gz
    $E/bcftools concat -a $W/genotypes/vcf/$g/chr22.control.vcf.gz $W/genotypes/vcf/$g/chr22.fillin.vcf.gz -Ou | $E/bcftools sort -T $Q/sorttmp2_$g -Oz -o $W/genotypes/vcf/$g/chr22.gate.vcf.gz
    $E/bcftools index -t -f $W/genotypes/vcf/$g/chr22.gate.vcf.gz
  fi
done
touch $W/genotypes/vcf/chr$C.done
