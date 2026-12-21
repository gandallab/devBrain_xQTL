#!/bin/bash
set -euo pipefail
p=$W/sqtl_new/cluster/leafcutter_perind.counts.nochr.gz.qqnorm_all
# Concatenated chromosomes can have repeated headers.
gzip -dc "$p.gz" | LC_ALL=C grep -v '^#' | cut -f4- | cmp - <(tail -n +2 "${p}_fixSubj.tsv")
