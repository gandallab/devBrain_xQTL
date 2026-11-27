#!/usr/bin/env python3
import sys, subprocess, gzip, os, pandas as pd
BCF='/scr1/users/gandalm/envs/pncqc/bin/bcftools'; W='/scr1/users/gandalm/wen_release/panels'; os.makedirs(W,exist_ok=True)
spec=pd.read_csv(sys.argv[1],sep='\t'); out=[]
def hdr(f):
    op=gzip.open if f.endswith('.gz') else open
    with op(f,'rt') as fh: return fh.readline().rstrip('\n').split('\t')
for _,rr in spec.iterrows():
    d=rr.to_dict(); r=type('R',(),d); miss=[k for k in ('cov','vcf') if not os.path.exists(d[k])]; bed_ok=os.path.exists(d['bed'])
    if miss: d['status']='missing:'+','.join(miss); out.append(d); print(d,flush=True); continue
    cv=hdr(r.cov)[1:]; b=hdr(r.bed)[4:] if bed_ok else cv
    v=subprocess.run([BCF,'query','-l',r.vcf],capture_output=True,text=True,check=True).stdout.split()
    ex=set()
    for f in r.exclude.split(','):
        for l in open(f): ex.update(l.split())
    S=[s for s in cv if s in set(b) and s in set(v) and s not in ex]
    nfeat=int(subprocess.run(f"zcat -f {r.bed} | tail -n +2 | wc -l",shell=True,capture_output=True,text=True).stdout) if bed_ok else -1
    ncov=sum(1 for _ in open(r.cov))-1
    open(f"{W}/{r.qtl}_{r.panel}.samples.txt",'w').write('\n'.join(S)+'\n')
    d.update(status='ok' if bed_ok else 'ok_cov_only',N=len(S),n_bed=len(b),n_cov_samples=len(cv),n_vcf=len(v),n_excluded_present=len((set(b)&set(v)&set(cv))&ex),n_covariate_rows=ncov,n_features=nfeat)
    out.append(d); print({k:d[k] for k in ('qtl','panel','N','n_bed','n_cov_samples','n_covariate_rows','n_features')},flush=True)
pd.DataFrame(out).to_csv(W+'/panels_n.tsv',sep='\t',index=False); open(W+'/DONE','w').write('ok')
