#!/bin/bash
set -eo pipefail
S=/mnt/isilon/gandal_lab/shared/dev-brain-bulk/wen-science-2024/_staging_v2; O=/scr1/users/gandalm/wen_fillin/v2build/md5; mkdir -p $O; cd $S
if [ "$SLURM_ARRAY_TASK_ID" = 0 ]; then
  find . -type f ! -name '*.GRCh38.tsv.gz' ! -name 'SCAFFOLD_SYMLINKS.txt' | sort | while read f; do printf "%s\t%s\t%s\n" "${f#./}" $(stat -c %s "$f") $(md5sum "$f" | cut -d' ' -f1); done > $O/small.tsv
else
  f=$(ls 01-coloc-ready/*.GRCh38.tsv.gz | sed -n "${SLURM_ARRAY_TASK_ID}p")
  printf "%s\t%s\t%s\n" "$f" $(stat -c %s "$f") $(md5sum "$f" | cut -d' ' -f1) > $O/t$SLURM_ARRAY_TASK_ID.tsv
fi
