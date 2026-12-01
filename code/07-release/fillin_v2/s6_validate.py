
# step 6A/B: (1) completeness of fill-in pairs genome-wide; (2) chr22 lambda fill-in vs control; (3) LD sign consistency on chr22
import sys, gzip, subprocess, numpy as np, pandas as pd
from scipy import stats
i=int(sys.argv[1]); W='/scr1/users/gandalm/wen_fillin'; E='/scr1/users/gandalm/envs/pncqc/bin'
rec=pd.read_csv(f'{W}/recipe/fillin_recipe.tsv',sep='\t').iloc[i-1]
q,p,g=rec.qtl,rec.panel,rec.genotype_set; O=f'{W}/nominal/{q}_{p}'; G=f'{W}/gate/{q}_{p}'
S=open(rec.sample_list).read().split()
# (1) completeness
bed=pd.read_csv(rec.phenotype_bed,sep='\t',usecols=[0,1,3],dtype={0:str},compression='gzip'); bed.columns=['chr','start','pid']
comp=[]
for c in range(1,23):
    st=np.sort(bed.start[bed.chr==str(c)].values.astype(np.int64)+1)
    s=pd.read_csv(f'{W}/genotypes/qc/chr{c}/fillin_sites_{g}.tsv',sep='\t',usecols=['pos37']).pos37.values.astype(np.int64)
    exp=int((np.searchsorted(st,s+1000000,side='right')-np.searchsorted(st,s-1000000,side='left')).sum())
    obs=int(open(f'{O}/chr{c}.done').read().split('\t')[3])
    comp.append(dict(qtl=q,panel=p,chr=c,fillin_sites=len(s),features=len(st),expected_pairs=exp,observed_pairs=obs))
comp=pd.DataFrame(comp); comp.to_csv(f'{O}/completeness.tsv',sep='\t',index=False)
# (2) chr22 lambda, fill-in vs control (same FastQTL run)
ctl=set(pd.read_csv(f'{W}/genotypes/qc/chr22/control_sites_{g}.tsv',sep='\t',usecols=['id38']).id38)
fil=set(pd.read_csv(f'{W}/genotypes/qc/chr22/fillin_sites_{g}.tsv',sep='\t',usecols=['id38']).id38)
pc=[];pf=[]; best={}; rng=np.random.default_rng(1)
with gzip.open(f'{G}/chr22.nominal.txt.gz','rt') as f:
    for l in f:
        x=l.split(); pid,sid=x[0],x[1]
        pv,sl=(float(x[3]),float(x[4])) if len(x)==5 else (float(x[6]),float(x[7]))
        if sid in fil:
            pf.append(pv)
            b=best.get(pid)
            if b is None or pv<b[1]: best[pid]=(sid,pv,sl)
        elif sid in ctl and rng.random()<0.2: pc.append(pv)
lam=lambda a: float(np.median(stats.chi2.isf(np.clip(np.array(a),1e-300,1),1))/stats.chi2.ppf(0.5,1))
res=dict(qtl=q,panel=p,chr22_pairs_fillin=len(pf),chr22_pairs_control_sampled=len(pc),lambda_fillin=lam(pf),lambda_control=lam(pc),
         frac_p_lt_1e5_fillin=float(np.mean(np.array(pf)<1e-5)),frac_p_lt_1e5_control=float(np.mean(np.array(pc)<1e-5)))
# (3) LD sign consistency: strongest fill-in variant per feature with P<1e-8, best-tagging control variant within 100 kb
sel=sorted([(v[1],k,v[0],v[2]) for k,v in best.items() if v[1]<1e-8])[:300]
need={k for _,k,_,_ in sel}
pos37={}
for kind in ('control','fillin'):
    t=pd.read_csv(f'{W}/genotypes/qc/chr22/{kind}_sites_{g}.tsv',sep='\t',usecols=['id38','pos37'])
    pos37.update(dict(zip(t.id38,t.pos37)))
rows={}
with gzip.open(f'{G}/chr22.nominal.txt.gz','rt') as f:
    for l in f:
        x=l.split()
        if x[0] in need and x[1] in ctl:
            pv,sl=(float(x[3]),float(x[4])) if len(x)==5 else (float(x[6]),float(x[7]))
            rows.setdefault(x[0],{})[x[1]]=(pv,sl)
vcf=f'{W}/genotypes/vcf/{g}/chr22.gate.vcf.gz'
DM={'0/0':0,'0|0':0,'0/1':1,'1/0':1,'0|1':1,'1|0':1,'1/1':2,'1|1':2}
ld=[]
for pv,pid,sid,sl in sel:
    p0=int(pos37[sid]); r=subprocess.run([E+'/bcftools','query','-r',f'22:{max(1,p0-100000)}-{p0+100000}','-s',','.join(S),'-f','%ID[\t%GT]\n',vcf],capture_output=True,text=True).stdout.splitlines()
    gt={y[0]:np.array([DM.get(t,np.nan) for t in y[1:]],float) for y in (l.split('\t') for l in r)}
    if sid not in gt: continue
    a=gt[sid]; bestr=(0,None)
    for k,v in gt.items():
        if k in rows.get(pid,{}):
            rr=np.corrcoef(a,v)[0,1]
            if np.isfinite(rr) and abs(rr)>abs(bestr[0]): bestr=(rr,k)
    if bestr[1] is None or abs(bestr[0])<0.8: continue
    cp,cs=rows[pid][bestr[1]]
    ld.append(dict(pid=pid,fill_sid=sid,fill_p=pv,fill_slope=sl,ctl_sid=bestr[1],r=bestr[0],ctl_p=cp,ctl_slope=cs,consistent=bool(np.sign(sl)==np.sign(bestr[0])*np.sign(cs))))
ld=pd.DataFrame(ld); ld.to_csv(f'{O}/ld_sign_check_chr22.tsv',sep='\t',index=False)
res.update(ld_pairs_tested=len(ld),ld_sign_consistent=float(ld.consistent.mean()) if len(ld) else np.nan,
           ld_sign_consistent_ctl_p_lt_1e8=float(ld[ld.ctl_p<1e-8].consistent.mean()) if len(ld) and (ld.ctl_p<1e-8).any() else np.nan,
           genome_expected_pairs=int(comp.expected_pairs.sum()),genome_observed_pairs=int(comp.observed_pairs.sum()),
           chrom_complete=int((comp.expected_pairs==comp.observed_pairs).sum()))
pd.DataFrame([res]).to_csv(f'{O}/validation.tsv',sep='\t',index=False); print(pd.DataFrame([res]).T.to_string())
