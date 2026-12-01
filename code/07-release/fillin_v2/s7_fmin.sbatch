#!/bin/bash
#SBATCH --partition=defq
#SBATCH --account=hpcusers
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=04:00:00
#SBATCH --job-name=wfill_fmin
#SBATCH --output=/scr1/users/gandalm/wen_fillin/logs/fmin_%A_%a.log
L=$(awk -F'\t' -v i=$SLURM_ARRAY_TASK_ID 'NR==i+1' /scr1/users/gandalm/wen_fillin/recipe/fillin_recipe.tsv)
/scr1/users/gandalm/envs/pncqc/bin/python /scr1/users/gandalm/wen_fillin/recipe/s7_fmin.py $(echo "$L" | cut -f1) $(echo "$L" | cut -f2)
