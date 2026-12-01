
import sys, pandas as pd, numpy as np
C=sys.argv[1]; W='/scr1/users/gandalm/wen_fillin'; T=f'{W}/genotypes/qc/chr{C}'
f=pd.read_csv(f'/scr1/users/gandalm/wen_xqtl_audit/genotypes/s3/chr{C}.fate.tsv.gz',sep='\t',dtype=str,keep_default_na=False)
f['cp']='chr'+C+':'+f.pos38
dup=set(open(f'{T}/dup.txt').read().split())
f['dup']=f.cp.isin(dup)
AF={'mixed':'AF654','eur':'AF_eur','amr':'AF_amr','afr':'AF_afr'}
val=[]; 
for g in AF:
    ps=set(open(f'{T}/pass_{g}.snplist').read().split())
    qc=f.cp.isin(ps) & ~f.dup
    af=pd.to_numeric(f[AF[g]])
    pres=f['st_'+g].isin(['same','swapped','pos_only'])
    lift=(f.pos37!='0')&(f.strand=='1')
    snv=f.snv=='True'; mm=f.hg19_ref_mismatch=='True'
    base=snv&lift&~mm
    altmin=base&(af<0.5); altmaj=base&(af>=0.5)
    for cls,msk in (('snv_altminor',altmin),('snv_altmajor',altmaj),('indel_lift_ok',(~snv)&lift&~mm),('unliftable_or_strand',~lift),('ref_mismatch',lift&mm)):
        val.append(dict(chr=C,group=g,cls=cls,n=int(msk.sum()),qc_pass=int((msk&qc).sum()),present_v1=int((msk&pres).sum()),
            pass_and_present=int((msk&qc&pres).sum()),pass_not_present=int((msk&qc&~pres).sum()),present_not_pass=int((msk&~qc&pres).sum()),
            dup=int((msk&f.dup).sum())))
    fill=altmaj&qc&(f['st_'+g]=='absent')
    out=f.loc[fill,['pos38','id38','ref','alt','pos37','R2']].copy(); out.insert(0,'chrom',C); out['alt_af_group']=af[fill].values
    out.to_csv(f'{T}/fillin_sites_{g}.tsv',sep='\t',index=False)
    # control set for the chr22 gate: v1 'same' SNVs that pass the rebuilt QC
    if C=='22':
        ctl=f.loc[altmin&qc&(f['st_'+g]=='same'),['pos38','id38','ref','alt','pos37','R2']].copy(); ctl.insert(0,'chrom',C)
        ctl.to_csv(f'{T}/control_sites_{g}.tsv',sep='\t',index=False)
pd.DataFrame(val).to_csv(f'{T}/validation.tsv',sep='\t',index=False)
print(pd.DataFrame(val).to_string())
