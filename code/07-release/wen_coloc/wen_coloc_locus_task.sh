#!/bin/bash
# SLURM array task for wen_coloc: locus number = SLURM_ARRAY_TASK_ID (row of loci.tsv after the header)
set -euo pipefail
# SLURM runs a spooled copy of this script, so the tools directory is passed as argument 2
RUN=$1
HERE=${2:?usage: wen_coloc_locus_task.sh RUN_DIR TOOLS_DIR}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
PY=$(sed -n 's/^ *"python": *"\([^"]*\)".*/\1/p' "$HERE/wen_coloc_config.json" | head -1)
L=$(awk -v i=$((SLURM_ARRAY_TASK_ID+1)) 'NR==i{print $1}' "$RUN/loci.tsv")
exec "$PY" "$HERE/wen_coloc_locus.py" "$RUN" "$L"
