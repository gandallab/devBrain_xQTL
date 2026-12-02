#!/bin/bash
# s7_validate.sh : validate one v2 coloc-ready table (array index = recipe row)
set -eo pipefail
i=${SLURM_ARRAY_TASK_ID}; W=/scr1/users/gandalm/wen_fillin; E=/scr1/users/gandalm/envs/pncqc/bin
REL=/mnt/isilon/gandal_lab/shared/dev-brain-bulk/wen-science-2024
L=$(awk -F'\t' -v i=$i 'NR==i+1' $W/recipe/fillin_recipe.tsv); q=$(echo "$L" | cut -f1); p=$(echo "$L" | cut -f2)
B=$W/v2build/${q}_${p}; V1=$REL/01-coloc-ready/${q}_${p}.GRCh38.tsv.gz; V2=$REL/_staging_v2/01-coloc-ready/${q}_${p}.GRCh38.tsv.gz
D=0; if [ $q = sqtl ] && { [ $p = female ] || [ $p = male ]; }; then D=1; fi
: > $B/val_chr.tsv
for C in $(seq 1 22); do
  n1=$($E/tabix $V1 $C | wc -l)
  $E/tabix $V2 $C | tee >(awk -F'\t' '$22=="v1"' | cut -f1-21 | md5sum | cut -d' ' -f1 > $B/chr$C.v2v1.md5) \
   | awk -F'\t' -v C=$C 'BEGIN{OFS="\t"} {if($2!=lp){ if(hv&&hf) ov++; hv=0; hf=0; lp=$2 } if($22=="v1"){a++; hv=1} else if($22=="fillin"){b++; hf=1; if(b%1000==1) print $0 > "/dev/stderr"} else bad++} END{if(hv&&hf) ov++; print C,a+0,b+0,ov+0,bad+0}' 2> $B/chr$C.fsample > $B/chr$C.vstat
  sleep 2
  printf "%s\t%s\t%s\t%s\t%s\n" "$(cat $B/chr$C.vstat)" $n1 "$(cat $B/chr$C.v2v1.md5)" "$(cat $B/chr$C.v1out.md5)" "$(awk -v c=$C '$3==c{print $5}' $B/counts.tsv)" >> $B/val_chr.tsv
done
cat $B/chr*.fsample > $B/fill_sample.tsv
$E/python $W/recipe/s7_validate.py $q $p $D
