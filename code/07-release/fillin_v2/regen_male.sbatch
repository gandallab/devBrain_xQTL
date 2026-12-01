#!/bin/bash
#SBATCH --partition=defq
#SBATCH --account=hpcusers
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=03:00:00
#SBATCH --job-name=wfill_regen
#SBATCH --output=/scr1/users/gandalm/wen_fillin/logs/regen_male_%j.log
set -eo pipefail
W=/scr1/users/gandalm/wen_fillin; O=$W/gate/sqtl_male
CV=$(awk -F'\t' '$1=="sqtl" && $2=="male"{print $8}' $W/recipe/fillin_recipe.tsv)
$W/bin/fastQTL.delaneau.static --vcf $W/genotypes/vcf/mixed/chr22.gate.vcf.gz --bed /mnt/isilon/gandal_lab/globus/hoffman2_cindywen/isoform_twas/sqtl_new/data/lc.m.bed.gz --cov $CV --include-samples /mnt/isilon/gandal_lab/shared/dev-brain-bulk/wen-science-2024/00_restricted/panel_samples/sqtl_male.samples.txt --region 22 --window 1e6 --normal --seed 123 --out $O/chr22.nominal.txt.gz --log $O/chr22.fastqtl.log > /dev/null 2>&1
gzip -t $O/chr22.nominal.txt.gz
rm -f $O/chr22.win2e6.nominal.txt.gz
/scr1/users/gandalm/envs/pncqc/bin/python $W/recipe/s4_compare.py sqtl male mixed $O
SLURM_ARRAY_TASK_ID=22 /scr1/users/gandalm/envs/pncqc/bin/python $W/recipe/s6_validate.py 22
