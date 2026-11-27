#!/usr/bin/env python3
# Common variants in the cohort's own imputed hg38 genotypes (merge.vcf) that are ABSENT from a Wen QTL panel
# (mostly ALT-major sites dropped by the 2022 plink1.9 + CrossMap step). For proxy lookup before interpreting a negative coloc.
import pandas as pd, numpy as np
A='/scr1/users/gandalm/wen_xqtl_audit/genotypes'; REL='/mnt/isilon/gandal_lab/shared/dev-brain-bulk/wen-science-2024'
out=[]
for c in range(1,23):
    f=pd.read_csv(f'{A}/s3/chr{c}.fate.tsv.gz',sep='\t',usecols=['pos38','id38','ref','alt','AF654','AF_eur','AF_amr','AF_afr','st_mixed','st_eur','st_amr','st_afr'])
    f=f[(f.AF654>=0.01)&(f.AF654<=0.99)]
    ab=f[['st_mixed','st_eur','st_amr','st_afr']].eq('absent')
    f=f[ab.any(axis=1)].copy(); f.insert(0,'chrom',str(c))
    for p in ['mixed','eur','amr','afr']: f[f'absent_in_{p}']=f.pop(f'st_{p}').eq('absent')
    f['alt_major_in_cohort']=f.AF654>0.5
    out.append(f.rename(columns={'pos38':'pos_hg38','id38':'snp_hg38','AF654':'alt_af_cohort654'}))
U=pd.concat(out); U['snp_hg38']=U.snp_hg38.str.replace('^chr','',regex=True)
U.to_csv(f'{REL}/02-annotation/untested_common_variants.GRCh38.tsv.gz',sep='\t',index=False)
print(len(U), U.alt_major_in_cohort.mean(), U[['absent_in_mixed','absent_in_eur','absent_in_amr','absent_in_afr']].sum().to_dict())
