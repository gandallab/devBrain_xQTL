
import gzip, numpy as np, pandas as pd, sys
W='/scr1/users/gandalm/wen_fillin'; out=[]
for q in ('eqtl','isoqtl','sqtl'):
    fil=set(pd.read_csv(f'{W}/genotypes/qc/chr22/fillin_sites_eur.tsv',sep='\t',usecols=['id38']).id38)
    ctl=set(pd.read_csv(f'{W}/genotypes/qc/chr22/control_sites_eur.tsv',sep='\t',usecols=['id38']).id38)
    bins=[0,0.05,0.1,0.2,0.3,0.4,0.5]; cnt={}
    with gzip.open(f'{W}/gate/{q}_tri1/chr22.nominal.txt.gz','rt') as f:
        for l in f:
            x=l.split(); k='fillin' if x[1] in fil else ('control' if x[1] in ctl else None)
            if k is None: continue
            b=np.searchsorted(bins,float(x[5]),side='right')-1; key=(k,min(b,5))
            n,s=cnt.get(key,(0,0)); cnt[key]=(n+1,s+(float(x[6])<1e-5))
    for (k,b),(n,s) in sorted(cnt.items()):
        out.append(dict(qtl=q,panel='tri1',set=k,maf_bin=f'{bins[b]}-{bins[b+1]}',pairs=n,frac_p_lt_1e5=s/n))
pd.DataFrame(out).to_csv(f'{W}/gate/maf_stratified_signal_tri1.tsv',sep='\t',index=False); print(pd.DataFrame(out).to_string())
