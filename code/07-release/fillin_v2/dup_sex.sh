#!/bin/bash
T=/mnt/isilon/gandal_lab/shared/dev-brain-bulk/wen-science-2024/01-coloc-ready/sqtl_female.GRCh38.tsv.gz
/scr1/users/gandalm/envs/pncqc/bin/tabix $T 22 | awk -F'\t' '{k=$6"|"$2; c[k]++; if(c[k]==2){d++; ex[d]=$0}} END{n=length(c); print "unique feature-pos",n,"pairs with >1 row",d; for(i=1;i<=3;i++) print ex[i]}'
/scr1/users/gandalm/envs/pncqc/bin/tabix $T 22:20348762-20348762 | head -6
