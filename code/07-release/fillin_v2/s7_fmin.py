
# v2 feature_min_p: per feature minimum nominal P over v1 + fill-in rows, with its GRCh38 position and origin
import sys, gzip, numpy as np, pandas as pd
q,p=sys.argv[1:3]; W='/scr1/users/gandalm/wen_fillin'; REL='/mnt/isilon/gandal_lab/shared/dev-brain-bulk/wen-science-2024'
P=pd.read_csv(f'{REL}/02-annotation/panels.tsv',sep='\t'); g=P[(P.qtl_type==q)&(P.panel==p)].genotype_panel.iloc[0]
best={}
for c in range(1,23):
    s=pd.read_csv(f'{W}/genotypes/qc/chr{c}/fillin_sites_{g}.tsv',sep='\t',dtype=str); p38=dict(zip(s.id38,s.pos38))
    with gzip.open(f'{W}/nominal/{q}_{p}/chr{c}.nominal.txt.gz','rt') as f:
        for l in f:
            x=l.split(); pv=float(x[3] if len(x)==5 else x[6])
            b=best.get(x[0])
            if b is None or pv<b[0]: best[x[0]]=(pv,str(c),p38[x[1]])
fi=pd.DataFrame([(k,)+v for k,v in best.items()],columns=['feature_id','min_p_fill','chrom_fill','pos_fill'])
v1=pd.read_csv(f'{REL}/01-coloc-ready/feature_min_p.{q}_{p}.tsv.gz',sep='\t',dtype={'chrom':str})
m=v1.merge(fi,on='feature_id',how='outer')
usefill=m.min_p.isna()|(m.min_p_fill<m.min_p)
out=pd.DataFrame({'feature_id':m.feature_id,'min_p':np.where(usefill,m.min_p_fill,m.min_p),'chrom':np.where(usefill,m.chrom_fill,m.chrom),
                  'pos_hg38_of_min_p':np.where(usefill,m.pos_fill,m.pos_hg38_of_min_p),'origin_of_min_p':np.where(usefill,'fillin','v1'),'min_p_v1':m.min_p})
import os; os.makedirs(f'{REL}/_staging_v2/01-coloc-ready',exist_ok=True)
out.to_csv(f'{REL}/_staging_v2/01-coloc-ready/feature_min_p.{q}_{p}.tsv.gz',sep='\t',index=False)
print(q,p,len(v1),len(out),'min from fill-in',int(usefill.sum()))
