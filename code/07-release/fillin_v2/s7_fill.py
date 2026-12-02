
# s7_fill.py q p C : convert fill-in FastQTL rows (one chromosome) to the release schema; unsorted TSV to stdout
import sys, gzip, numpy as np, pandas as pd
from scipy.stats import norm
q,p,C=sys.argv[1:4]
W='/scr1/users/gandalm/wen_fillin'; REL='/mnt/isilon/gandal_lab/shared/dev-brain-bulk/wen-science-2024'
P=pd.read_csv(f'{REL}/02-annotation/panels.tsv',sep='\t'); r=P[(P.qtl_type==q)&(P.panel==p)].iloc[0]
g=r.genotype_panel; N=int(r.N); coloc_ok=bool(r.coloc_ready)
st=pd.read_csv(f'{W}/genotypes/qc/chr{C}/fillin_sites_{g}.tsv',sep='\t',dtype=str)
site={a:(b,c) for a,b,c in zip(st.id38,st.pos38,st.pos37)}
maf={}
for l in open(f'{W}/v2build/{q}_{p}/chr{C}.af'):
    i,a=l.split(); a=float(a); maf[i]=str(round(min(a,1-a),5))
rs={}
for l in open(f'{W}/v2build/pos2rs/chr{C}.tsv'):
    k,v=l.rstrip('\n').split('\t'); rs[k]=v
ft={'eqtl':'genes','isoqtl':'isoforms','sqtl':'introns'}[q]
F=pd.read_csv(f'{REL}/02-annotation/features_{ft}.tsv.gz',sep='\t',dtype=str,usecols=lambda c: c in ('feature_id','gene_name','gene_id'))
F['ensg']=F.feature_id if q=='eqtl' else F.gene_id
F=F.drop_duplicates('feature_id'); fmap={a:(b if isinstance(b,str) else 'NA', c if isinstance(c,str) else 'NA') for a,b,c in zip(F.feature_id,F.gene_name,F.ensg)}
ds=f'Wen2024_fetalbrain_{q}_{p}'; out=sys.stdout; n=0; bad=0
buf=[]
def flush():
    pids,sids,dists,ps,bs=zip(*buf)
    pv=np.array(ps,float); bv=np.array(bs,float)
    with np.errstate(divide='ignore',invalid='ignore'):
        z=np.sign(bv)*norm.isf(np.clip(pv,1e-300,None)/2); se=np.abs(bv/z)   # P underflow guard (no P == 0 in the 2.0 build)
    fin=np.isfinite(se)&(se>0)
    se_s=np.where(fin,np.char.mod('%.6g',np.where(fin,se,0)),'NA'); z_s=np.where(np.isfinite(z),np.char.mod('%.5g',np.where(np.isfinite(z),z,0)),'NA')
    lines=[]
    for k in range(len(buf)):
        sid=sids[k]; p38,p37=site[sid]; _,_,ref,alt=sid.split(':')
        gs,en=fmap.get(pids[k],('NA','NA'))
        u='TRUE' if (coloc_ok and fin[k]) else 'FALSE'
        lines.append('\t'.join((C,p38,f'{C}:{p38}:{ref}:{alt}',alt,ref,pids[k],gs,en,q,bs[k],se_s[k],z_s[k],ps[k],maf[sid],str(N),ds,sid,rs.get(f'{C}:{p38}',''),p37,dists[k],u,'fillin')))
    out.write('\n'.join(lines)+'\n'); buf.clear()
with gzip.open(f'{W}/nominal/{q}_{p}/chr{C}.nominal.txt.gz','rt') as f:
    for l in f:
        x=l.split()
        if len(x)==5: buf.append((x[0],x[1],x[2],x[3],x[4]))
        else: buf.append((x[0],x[1],x[2],x[6],x[7]))
        n+=1
        if len(buf)>=500000: flush()
if buf: flush()
sys.stderr.write(f'chr{C} fillin rows {n}\n')
