#!/bin/bash
#SBATCH --partition=defq
#SBATCH --account=hpcusers
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:30:00
#SBATCH --output=/scr1/users/gandalm/wen_fillin/logs/fate_profile_%j.log
/scr1/users/gandalm/envs/pncqc/bin/python /scr1/users/gandalm/wen_fillin/recipe/fate_profile.py
touch /scr1/users/gandalm/wen_fillin/recipe/fate_profile.done
