
# step 6C: direction of fill-in eQTL effects vs Walker 2019 (fetal, hg19) and MetaBrain cortex EUR (GRCh38); v1 baseline at the same P threshold
import gzip, subprocess, numpy as np, pandas as pd
W='/scr1/users/gandalm/wen_fillin'; R='/mnt/isilon/gandal_lab/shared/dev-brain-bulk/wen-science-2024'
P='/mnt/isilon/gandal_lab/globus/hoffman2_cindywen/isoform_twas'; GD='/mnt/isilon/gandal_lab/globus/hoffman2_shared/GenomicDatasets'
PT=1e-5; out=[]
SIG={'mixed':P+'/eqtl_new/results/mixed_nominal_90hcp/significant_assoc.txt','eur':P+'/eqtl_new/results/eur_nominal_50HCP/significant_assoc.txt'}
def fillin(pan):
    g=pan; site={}
    for c in range(1,23):
        t=pd.read_csv(f'{W}/genotypes/qc/chr{c}/fillin_sites_{g}.tsv',sep='\t',dtype=str)
        for a,b,p38 in zip(t.id38,t.pos37,t.pos38): site[a]=(str(c),int(b),int(p38))
    rows=[]
    for c in range(1,23):
        with gzip.open(f'{W}/nominal/eqtl_{pan}/chr{c}.nominal.txt.gz','rt') as f:
            for l in f:
                x=l.split()
                if float(x[3])<PT:
                    ch,p37,p38=site[x[1]]; _,_,ref,alt=x[1].split(':')
                    rows.append((x[0],ch,p37,p38,ref,alt,float(x[4]),float(x[3])))
    return pd.DataFrame(rows,columns=['gene','chrom','pos37','pos38','ref','alt','slope','p'])
def v1(pan):
    s=pd.read_csv(SIG[pan],sep='\t',dtype={'pid':str,'sid':str}); s=s[s.npval<PT]
    v=pd.read_csv(f'{R}/02-annotation/variants_{pan}.tsv.gz',sep='\t',dtype=str,usecols=['sid','chr','pos_hg19','pos_hg38','ref_hg19','alt_hg19','is_indel'])
    v=v[v.is_indel=='False'].drop_duplicates('sid')
    m=s.merge(v,on='sid',how='inner')
    return pd.DataFrame({'gene':m.pid,'chrom':m.chr,'pos37':m.pos_hg19.astype(int),'pos38':pd.to_numeric(m.pos_hg38,errors='coerce'),'ref':m.ref_hg19,'alt':m.alt_hg19,'slope':m.slope,'p':m.npval})
wk=pd.read_csv(f'{GD}/FetalBrain/Walker2019_eQTL/fetal_fdr.05_info.txt',sep=r'\s+',header=None,names=['gene','wsid','dist','wp','wslope','wbp','chrom','pos37','wref','walt'],dtype={'chrom':str,'wref':str,'walt':str})
wk['gene']=wk.gene.str.split('.').str[0]
def conc(a,b): m=(a!=0)&(b!=0); return int(m.sum()), float((np.sign(a[m])==np.sign(b[m])).mean()) if m.sum() else np.nan
sets={}
for pan in ('mixed','eur'):
    sets[(pan,'fillin')]=fillin(pan); sets[(pan,'v1')]=v1(pan)
    print(pan, {k[1]:len(v) for k,v in sets.items() if k[0]==pan}, flush=True)
genes=set().union(*[set(d.gene) for d in sets.values()])
open(f'{W}/nominal/ext_genes.txt','w').write('\n'.join(genes)+'\n')
mbf=f'{W}/nominal/metabrain_p1e5.tsv'
open(mbf,'w').close()
for c in range(1,23):
    fn=f'{GD}/MetaBrain/2021-07-23-cortex-EUR-80PCs-chr{c}.txt.gz'
    cmd=("zcat %s | LC_ALL=C awk -F'\\t' 'NR==FNR{k[$1]; next} FNR>1{split($1,a,\".\"); if ((a[1] in k) && $12<1e-5) print a[1]\"\\t\"$7\"\\t\"$8\"\\t\"$9\"\\t\"$10\"\\t\"$15}' %s - >> %s" % (fn,f'{W}/nominal/ext_genes.txt',mbf))
    subprocess.run(cmd,shell=True,check=True,executable='/bin/bash')
mb=pd.read_csv(mbf,sep='\t',header=None,names=['gene','chrom','pos38','alleles','ea','mbeta'],dtype={'chrom':str,'alleles':str,'ea':str}).drop_duplicates(['gene','chrom','pos38'])
print('metabrain rows',len(mb),flush=True)
for (pan,kind),d in sets.items():
    j=d.merge(wk,on=['gene','chrom','pos37'],how='inner')
    o=np.where((j.wref==j.ref)&(j.walt==j.alt),1,np.where((j.wref==j.alt)&(j.walt==j.ref),-1,0)); j=j[o!=0]; o=o[o!=0]
    n,cc=conc(j.slope.values,o*j.wslope.values)
    out.append(dict(resource='Walker2019_fetal_FDR05',panel=f'eqtl_{pan}',set=kind,fetal_p_threshold=PT,n_pairs=n,sign_concordance=cc,alt_major_share=np.nan))
    d2=d.dropna(subset=['pos38']).copy(); d2['pos38']=d2.pos38.astype(int)
    j=d2.merge(mb,on=['gene','chrom','pos38'],how='inner')
    al=j.alleles.str.split('/',expand=True)
    ok=((al[0]==j.ref)&(al[1]==j.alt))|((al[0]==j.alt)&(al[1]==j.ref))
    j=j[ok]; o=np.where(j.ea==j.alt,1,np.where(j.ea==j.ref,-1,0)); j=j[o!=0]; o=o[o!=0]
    n,cc=conc(j.slope.values,o*j.mbeta.values)
    out.append(dict(resource='MetaBrain_cortex_EUR_p1e5',panel=f'eqtl_{pan}',set=kind,fetal_p_threshold=PT,n_pairs=n,sign_concordance=cc,alt_major_share=np.nan))
pd.DataFrame(out).to_csv(f'{W}/nominal/external_direction.tsv',sep='\t',index=False); print(pd.DataFrame(out).to_string())
