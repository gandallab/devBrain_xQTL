#!/bin/bash
# split the lab hg38 pos->rsID map by chromosome (keys C:pos)
set -eo pipefail
O=/scr1/users/gandalm/wen_fillin/v2build/pos2rs; mkdir -p $O
awk -F'\t' -v o=$O '{split($1,a,":"); c=a[1]; sub(/^chr/,"",c); if (c ~ /^[0-9]+$/ && c+0>=1 && c+0<=22) print c":"a[2]"\t"$2 > o"/chr"c".tsv"}' /mnt/isilon/gandal_lab/lijj/magma_w10rs/pos2rs.tsv
wc -l $O/chr*.tsv | tail -1; touch $O/DONE
