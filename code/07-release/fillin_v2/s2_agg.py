
import pandas as pd, numpy as np
W='/scr1/users/gandalm/wen_fillin'
AF={'mixed':'AF654','eur':'AF_eur','amr':'AF_amr','afr':'AF_afr'}
val=pd.concat([pd.read_csv(f'{W}/genotypes/qc/chr{c}/validation.tsv',sep='\t') for c in range(1,23)])
val.groupby(['group','cls']).sum(numeric_only=True).drop(columns='chr').reset_index().to_csv(f'{W}/genotypes/qc/validation_genome.tsv',sep='\t',index=False)
bins=np.round(np.arange(0,1.0001,0.05),2); out=[]; cnt=[]
for c in range(1,23):
    f=pd.read_csv(f'/scr1/users/gandalm/wen_xqtl_audit/genotypes/s3/chr{c}.fate.tsv.gz',sep='\t',dtype=str,keep_default_na=False,
                  usecols=['pos38','id38','snv','AF654','AF_eur','AF_amr','AF_afr','st_mixed','st_eur','st_amr','st_afr'])
    f=f[f.snv=='True']
    for g in AF:
        fi=set(pd.read_csv(f'{W}/genotypes/qc/chr{c}/fillin_sites_{g}.tsv',sep='\t',dtype=str).id38)
        af=pd.to_numeric(f[AF[g]]); maf=np.minimum(af,1-af); com=maf>=0.01
        pres=f['st_'+g].isin(['same','swapped','pos_only']); fil=f.id38.isin(fi)
        b=pd.cut(af[com],bins,include_lowest=True,labels=bins[:-1])
        d=pd.DataFrame({'bin':b,'v1':pres[com].values,'fill':fil[com].values})
        t=d.groupby('bin',observed=False).agg(n=('v1','size'),v1=('v1','sum'),fill=('fill','sum')).reset_index(); t['group']=g; t['chr']=c
        out.append(t); cnt.append(dict(chr=c,group=g,fillin_sites=len(fi),common_snv=int(com.sum()),v1_common=int((pres&com).sum()),fill_common=int((fil&com).sum())))
cv=pd.concat(out).groupby(['group','bin'],observed=False)[['n','v1','fill']].sum().reset_index()
cv.to_csv(f'{W}/genotypes/qc/coverage_by_altaf_bins.tsv',sep='\t',index=False)
ct=pd.DataFrame(cnt); ct.to_csv(f'{W}/genotypes/qc/fillin_counts_by_chr.tsv',sep='\t',index=False)
print(ct.groupby('group').sum(numeric_only=True).drop(columns='chr').to_string())
