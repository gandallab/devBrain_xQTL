
import pandas as pd, numpy as np
W='/scr1/users/gandalm/wen_fillin'; REL='/mnt/isilon/gandal_lab/shared/dev-brain-bulk/wen-science-2024'
u=pd.read_csv(f'{REL}/02-annotation/untested_common_variants.GRCh38.tsv.gz',sep='\t',dtype=str)
n0=len(u); st={'v1_rows':n0}
for g in ('mixed','eur','amr','afr'):
    keys=set()
    for c in range(1,23):
        s=pd.read_csv(f'{W}/genotypes/qc/chr{c}/fillin_sites_{g}.tsv',sep='\t',dtype=str,usecols=['pos38','ref','alt'])
        keys|=set(str(c)+':'+s.pos38+':'+s.ref+':'+s.alt)
    col=f'absent_in_{g}'; was=u[col]=='True'; now=was&~u.snp_hg38.isin(keys)
    st[f'{col}_v1']=int(was.sum()); st[f'{col}_v2']=int(now.sum()); u[col]=np.where(now,'True','False')
keep=(u[[f'absent_in_{g}' for g in ('mixed','eur','amr','afr')]]=='True').any(axis=1)
u=u[keep]; st['v2_rows']=len(u)
u.to_csv(f'{REL}/_staging_v2/02-annotation/untested_common_variants.GRCh38.tsv.gz',sep='\t',index=False,compression={'method':'gzip','compresslevel':4})
pd.DataFrame([st]).to_csv(f'{W}/v2build/untested_v2.check.tsv',sep='\t',index=False); print(st)
