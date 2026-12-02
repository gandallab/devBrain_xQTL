
# step 2b: chromosome-aware liftover filter for fill-in/control sites + explain ALT-minor pass-not-present
import sys, os, shutil, numpy as np, pandas as pd
sys.path.insert(0,'/scr1/users/gandalm/wen_xqtl_audit/genotypes/scripts')
from lift import Lifter
W='/scr1/users/gandalm/wen_fillin'
L=Lifter('/scr1/users/gandalm/wen_xqtl_audit/genotypes/GRCh38_to_GRCh37.chain.gz')
rows=[]
for c in range(1,23):
    C=str(c); Q=f'{W}/genotypes/qc/chr{C}'
    for g in ('mixed','eur','amr','afr'):
        for kind in ('fillin','control'):
            fn=f'{Q}/{kind}_sites_{g}.tsv'
            if not os.path.exists(fn): continue
            pre=fn.replace('.tsv','.prelift.tsv')
            if not os.path.exists(pre): shutil.copy(fn,pre)
            t=pd.read_csv(pre,sep='\t',dtype=str)
            qc,qp,st=L.lift(C,t.pos38.astype(int).values)
            ok=(qc==C)&(qp==t.pos37.astype(int).values)&(st==1)
            t[ok].to_csv(fn,sep='\t',index=False)
            rows.append(dict(chr=c,group=g,kind=kind,n_before=len(t),n_after=int(ok.sum()),other_chrom=int((qc!=C).sum()),
                             other_contig_nonauto=int(np.isin(qc,[str(i) for i in range(1,23)],invert=True).sum())))
    # explain ALT-minor pass-not-present (mixed)
    f=pd.read_csv(f'/scr1/users/gandalm/wen_xqtl_audit/genotypes/s3/chr{C}.fate.tsv.gz',sep='\t',dtype=str,keep_default_na=False,
                  usecols=['pos38','snv','pos37','strand','hg19_ref_mismatch','AF654','st_mixed'])
    ps=set(open(f'{Q}/pass_mixed.snplist').read().split()); dup=set(open(f'{Q}/dup.txt').read().split())
    cp='chr'+C+':'+f.pos38
    m=(f.snv=='True')&(f.pos37!='0')&(f.strand=='1')&(f.hg19_ref_mismatch=='False')&(pd.to_numeric(f.AF654)<0.5)&cp.isin(ps)&~cp.isin(dup)&(f.st_mixed=='absent')
    qc,qp,st=L.lift(C,f.pos38[m].astype(int).values)
    rows.append(dict(chr=c,group='mixed',kind='altminor_pass_not_present',n_before=int(m.sum()),n_after=int((qc==C).sum()),other_chrom=int((qc!=C).sum()),
                     other_contig_nonauto=int(np.isin(qc,[str(i) for i in range(1,23)],invert=True).sum())))
    print(c,flush=True)
r=pd.DataFrame(rows); r.to_csv(f'{W}/genotypes/qc/relift_filter.tsv',sep='\t',index=False)
print(r.groupby(['group','kind'])[['n_before','n_after','other_chrom','other_contig_nonauto']].sum().to_string())
