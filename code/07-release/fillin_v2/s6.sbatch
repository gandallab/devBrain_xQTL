#!/bin/bash
#SBATCH --partition=defq
#SBATCH --account=hpcusers
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=06:00:00
#SBATCH --job-name=wfill_s6
#SBATCH --output=/scr1/users/gandalm/wen_fillin/logs/s6_%A_%a.log
/scr1/users/gandalm/envs/pncqc/bin/python /scr1/users/gandalm/wen_fillin/recipe/s6_validate.py $SLURM_ARRAY_TASK_ID
