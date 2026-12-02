#!/bin/bash
#SBATCH --partition=defq
#SBATCH --account=hpcusers
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=03:00:00
#SBATCH --job-name=wfill_sexwin
#SBATCH --output=/scr1/users/gandalm/wen_fillin/logs/sexwin_%j.log
set -eo pipefail
W=/scr1/users/gandalm/wen_fillin
O=$W/gate/sqtl_female
$W/bin/fastQTL.delaneau.static --vcf $W/genotypes/vcf/mixed/chr22.gate.vcf.gz --bed /mnt/isilon/gandal_lab/globus/hoffman2_cindywen/isoform_twas/sqtl_new/data/lc.f.bed.gz --cov /mnt/isilon/gandal_lab/shared/dev-brain-bulk/wen-science-2024/00_restricted/qtl_inputs_from_gandalNAS/sqtl_new/data/sex_specific/f_20HCP_cov.txt --include-samples /mnt/isilon/gandal_lab/shared/dev-brain-bulk/wen-science-2024/00_restricted/panel_samples/sqtl_female.samples.txt --region 22 --window 2e6 --normal --seed 123 --out $O/chr22.win2e6.nominal.txt.gz --log $O/chr22.win2e6.log > /dev/null 2>&1
/scr1/users/gandalm/envs/pncqc/bin/python $W/recipe/s4_sexwin.py sqtl female mixed $O
