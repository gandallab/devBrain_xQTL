
import sys, gzip, subprocess, zlib, numpy as np, pandas as pd
q,p,g,O=sys.argv[1:5]
W='/scr1/users/gandalm/wen_fillin'; R='/mnt/isilon/gandal_lab/shared/dev-brain-bulk/wen-science-2024'
E='/scr1/users/gandalm/envs/pncqc/bin'; Q=f'{W}/genotypes/qc/chr22'
frac={'eqtl':1,'isoqtl':5,'sqtl':10}[q]
keep=lambda pid: frac==1 or zlib.crc32(pid.encode())%frac==0
site={}
for kind in ('control','fillin'):
    t=pd.read_csv(f'{Q}/{kind}_sites_{g}.tsv',sep='\t',dtype=str)
    for i,p38 in zip(t.id38,t.pos38): site[i]=(kind,p38)
ctlpos=set(v[1] for v in site.values() if v[0]=='control')
new={}; nfill=0; fillp=[]; ncols=None; nall=0; pids=set()
with gzip.open(f'{O}/chr22.nominal.txt.gz','rt') as f:
    for l in f:
        x=l.split(); ncols=ncols or len(x); nall+=1
        if len(x)==5: pid,sid,dist,pv,sl=x
        else: pid,sid,dist,pv,sl=x[0],x[1],x[2],x[6],x[7]
        pids.add(pid)
        if sid not in site: continue
        kind,p38=site[sid]
        if kind=='fillin': nfill+=1; fillp.append(float(pv)); continue
        if keep(pid): new[(pid,p38)]=(dist,pv,sl)
t=f'{R}/01-coloc-ready/{q}_{p}.GRCh38.tsv.gz'
hdr=subprocess.run(f"zcat {t} | head -1",shell=True,capture_output=True,text=True).stdout.rstrip('\n').split('\t')
ix={k:hdr.index(k) for k in ('feature_id','pos','beta','p_value','tss_dist')}
pr=subprocess.Popen([E+'/tabix',t,'22'],stdout=subprocess.PIPE,text=True,bufsize=1<<20)
nv1=0; only_v1=0; j=[]; seen=set(); ndup=0; dupsame=0; firstp={}
for l in pr.stdout:
    x=l.rstrip('\n').split('\t'); fid=x[ix['feature_id']]; pos=x[ix['pos']]
    if pos not in ctlpos or not keep(fid): continue
    k=(fid,pos)
    if k in seen:
        ndup+=1; dupsame+= int(firstp.get(k)==x[ix['p_value']]); continue
    seen.add(k); firstp[k]=x[ix['p_value']]; nv1+=1; r=new.pop(k,None)
    if r is None: only_v1+=1; continue
    j.append((x[ix['beta']],x[ix['p_value']],x[ix['tss_dist']],r[2],r[1],r[0]))
only_new=len(new)
J=pd.DataFrame(j,columns=['beta','p_value','tss_dist','slope','npval','dist'])
pn=lambda s: pd.to_numeric(s,errors='coerce')
b1,b2,p1,p2=pn(J.beta),pn(J.slope),pn(J.p_value),pn(J.npval)
hb=b1.notna().any()
res=dict(qtl=q,panel=p,genotype_set=g,compare_fraction=f'1/{frac}',fastqtl_out_cols=ncols,fastqtl_rows=nall,phenotypes_tested=len(pids),
  v1_pairs_compared=nv1,v1_duplicate_rows=ndup,v1_duplicate_same_p=dupsame,joined=len(J),only_v1=only_v1,only_new=only_new,
  dist_equal=float((J.tss_dist==J.dist).mean()),p_string_equal=float((J.p_value==J.npval).mean()),
  p_max_rel_diff=float(np.nanmax(np.abs(p1-p2)/np.maximum(p1,1e-300))),
  slope_string_equal=float((J.beta==J.slope).mean()) if hb else np.nan,
  slope_max_abs_diff=float(np.nanmax(np.abs(b1-b2))) if hb else np.nan,
  slope_pearson=float(np.corrcoef(b1,b2)[0,1]) if hb else np.nan,
  slope_sign_agree=float((np.sign(b1)==np.sign(b2)).mean()) if hb else np.nan,
  fillin_pairs=nfill,fillin_min_p=float(min(fillp)) if fillp else np.nan,fillin_n_p_lt_1e8=int(sum(v<1e-8 for v in fillp)))
res['gate_pass']=bool(res['only_v1']==0 and res['only_new']==0 and res['joined']>0 and res['p_max_rel_diff']<1e-4 and (not hb or (res['slope_max_abs_diff']<1e-5 and res['slope_sign_agree']==1.0)))
pd.DataFrame([res]).to_csv(f'{O}/gate.tsv',sep='\t',index=False)
J.sample(min(5000,len(J)),random_state=1).to_csv(f'{O}/gate_sample.tsv',sep='\t',index=False)
print(pd.DataFrame([res]).T.to_string())
