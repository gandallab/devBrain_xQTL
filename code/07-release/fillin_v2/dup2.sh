#!/bin/bash
T=/mnt/isilon/gandal_lab/shared/dev-brain-bulk/wen-science-2024/01-coloc-ready/sqtl_female.GRCh38.tsv.gz
/scr1/users/gandalm/envs/pncqc/bin/tabix $T 22:20000000-21000000 | awk -F'\t' '{if($2!=lp){delete s; delete L; lp=$2} k=$6; if(k in s){n++; if(L[k]==$0) same++; else {diff++; if(diff<=3){print "A\t"L[k]; print "B\t"$0}}} else {s[k]=1; L[k]=$0}; tot++} END{print "rows",tot,"dup",n,"identical_lines",same,"differing",diff}'
