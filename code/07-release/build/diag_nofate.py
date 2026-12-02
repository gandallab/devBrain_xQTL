#!/usr/bin/env python3
import pandas as pd, numpy as np
A='/scr1/users/gandalm/wen_xqtl_audit/genotypes'; VW='/scr1/users/gandalm/wen_release/variants'
V=pd.read_csv(f'{VW}/variants_mixed.tsv.gz',sep='\t',dtype={'chr':str})
nf=V[V.match=='no_fate']; print('no_fate',len(nf)); print(nf.chr.value_counts().head(8).to_dict()); print('indel frac',nf.is_indel.mean(),'rs frac',(nf.rsid.fillna('')!='').mean())
print(nf.head(5).to_string())
res=[]
for c in ['1','6','22']:
    f=pd.read_csv(f'{A}/s3/chr{c}.fate.tsv.gz',sep='\t',usecols=['pos38','id38','ref','alt','pos37','st_mixed','AF654','R2'])
    sub=nf[nf.chr==c]
    hit=sub.merge(f,left_on='pos_hg19',right_on='pos37',how='left')
    print('chr',c,'no_fate',len(sub),'with any fate row at pos37',hit.pos38.notna().groupby(hit.sid).any().sum(), 'status of those',hit.st_mixed.value_counts().to_dict())
    print(hit[hit.pos38.notna()].head(5)[['sid','pos_hg19','ref_hg19','alt_hg19','pos38','ref','alt','st_mixed','AF654']].to_string())
    print('fate pos37==0 rows',(f.pos37==0).sum(),'of',len(f))
