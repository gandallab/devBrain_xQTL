#!/bin/bash
#SBATCH --partition=defq
#SBATCH --account=hpcusers
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=03:00:00
#SBATCH --job-name=wfill_s3_22
#SBATCH --output=/scr1/users/gandalm/wen_fillin/logs/s3_22_%j.log
set -eo pipefail
export SLURM_ARRAY_TASK_ID=22
bash /scr1/users/gandalm/wen_fillin/recipe/s3_vcf.sh
/scr1/users/gandalm/envs/pncqc/bin/python /scr1/users/gandalm/wen_fillin/recipe/s3_check22.py
