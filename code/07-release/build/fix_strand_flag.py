# fix_strand_flag.py - release 1.2: recompute strand_flip_hg19_to_hg38 in 02-annotation/variants_<panel>.tsv.gz from the liftover
# strand of each variant's fate record (strand == -1); all other columns are copied unchanged and checked row by row.
# Usage: fix_strand_flag.py <mixed|eur|amr|afr>
import pandas as pd, numpy as np, gzip, sys, os, hashlib
A='/scr1/users/gandalm/wen_xqtl_audit/genotypes/s3'; REL='/mnt/isilon/gandal_lab/shared/dev-brain-bulk/wen-science-2024'
O='/scr1/users/gandalm/review_wen/fix/variants_new'; os.makedirs(O,exist_ok=True)
g=sys.argv[1]; src=f'{REL}/02-annotation/variants_{g}.tsv.gz'; dst=f'{O}/variants_{g}.tsv.gz'
cache={}
def fate(c):
    if c not in cache:
        cache.clear()
        f=pd.read_csv(f'{A}/chr{c}.fate.tsv.gz',sep='\t',usecols=['pos37','ref','alt','strand',f'st_{g}'],dtype={'ref':str,'alt':str})
        f=f[f[f'st_{g}']!='absent']; f['pos37']=pd.to_numeric(f.pos37,errors='coerce').astype('Int64').astype(str)
        cache[c]=f[['pos37','ref','alt','strand']]
    return cache[c]
st=dict(panel=g,rows=0,flip_true=0,flip_old_true=0,unmatched=0,flip_by_match={})
first=True
with gzip.open(dst,'wt',compresslevel=4) as out:
    for ch in pd.read_csv(src,sep='\t',dtype=str,chunksize=500000,keep_default_na=False):
        old=ch['strand_flip_hg19_to_hg38'].copy(); new=pd.Series(False,index=ch.index)
        for c,sub in ch.groupby('chr',sort=False):
            f=fate(c)
            k=sub[['pos_hg19','effect_allele','other_allele']].reset_index()
            m1=k.merge(f,left_on=['pos_hg19','other_allele','effect_allele'],right_on=['pos37','ref','alt'])   # same / lifted
            m2=k.merge(f,left_on=['pos_hg19','effect_allele','other_allele'],right_on=['pos37','ref','alt'])   # swapped (effect = hg38 REF)
            m=pd.concat([m1,m2]); fl=m.groupby('index').strand.apply(lambda s: bool((s.astype(float)==-1).any()))
            if len(fl): new.loc[fl.index]=fl.astype(bool).values
            st['unmatched']+=int(len(sub)-fl.index.nunique())
        ch['strand_flip_hg19_to_hg38']=np.where(new,'True','False')
        st['rows']+=len(ch); st['flip_true']+=int(new.sum()); st['flip_old_true']+=int(old.eq('True').sum())
        for k_,v_ in ch[new].match.value_counts().items(): st['flip_by_match'][k_]=st['flip_by_match'].get(k_,0)+int(v_)
        ch.to_csv(out,sep='\t',index=False,header=first); first=False
# check: every column except the flag is identical to the source
a=pd.read_csv(src,sep='\t',dtype=str,usecols=lambda x: x!='strand_flip_hg19_to_hg38',keep_default_na=False,chunksize=1000000)
b=pd.read_csv(dst,sep='\t',dtype=str,usecols=lambda x: x!='strand_flip_hg19_to_hg38',keep_default_na=False,chunksize=1000000)
same=True; n=0
for x,y in zip(a,b):
    n+=len(x); same&=x.reset_index(drop=True).equals(y.reset_index(drop=True))
st['other_columns_identical']=bool(same); st['rows_rechecked']=n
h=hashlib.md5(); fh=open(dst,'rb'); [h.update(b) for b in iter(lambda: fh.read(1<<24),b'')]; st['md5_new']=h.hexdigest()
print(st,flush=True); pd.Series(st).to_csv(f'{O}/stats_{g}.tsv',sep='\t',header=False)
