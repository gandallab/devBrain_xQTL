#!/usr/bin/env python3
# Step 3: per-genotype-panel variant table + in-sample LD pgen (IDs = hg38 chr:pos:ref:alt) + per-QTL-panel allele freqs.
import sys, os, gzip, subprocess, random, pandas as pd, numpy as np
g=sys.argv[1]                       # mixed | eur | amr | afr
A='/scr1/users/gandalm/wen_xqtl_audit/genotypes'; REL='/mnt/isilon/gandal_lab/shared/dev-brain-bulk/wen-science-2024'
W='/scr1/users/gandalm/wen_release/variants'; os.makedirs(W,exist_ok=True)
PL='/scr1/users/gandalm/envs/pncqc/bin/plink2'; ST='/scr1/users/gandalm/envs/pncqc/bin/samtools'
UKB='/mnt/isilon/gandal_lab/miaot/R01_APA/A2/RNA_APA/3utr_qtl/post_qtl/coloc/miscellaneous/UKBB_EUR/ukb_imp_eur_unrelated_ldref_hg38'
def sh(c): return subprocess.run(c,shell=True,check=True,capture_output=True,text=True,executable='/bin/bash').stdout
comp=str.maketrans('ACGT','TGCA')
def read_pvar(fn):
    nh=0
    with open(fn) as fh:
        for l in fh:
            if l.startswith('#'): nh+=1
            else: break
    return pd.read_csv(fn,sep='\t',header=None,skiprows=nh,dtype=str,low_memory=False), nh
pv,_=read_pvar(f'{A}/{g}.pvar'); pv=pv.iloc[:,:5]; pv.columns=['chr','pos_hg19','sid','ref_hg19','alt_hg19']; pv['pos_hg19']=pv.pos_hg19.astype(int)
print(g,'pvar variants',len(pv),'dup ids',pv.sid.duplicated().sum(),flush=True)
ukb=pd.read_csv(UKB+'.pvar',sep='\t',comment='#',header=None,names=['chr','pos','id','ref','alt'],dtype={'chr':str})
ukb['chr']=ukb.chr.str.replace('chr',''); ukb['key']=ukb.chr+':'+ukb.pos.astype(str)+':'+np.minimum(ukb.ref,ukb.alt)+':'+np.maximum(ukb.ref,ukb.alt)
ukbkeys=set(ukb.key); print('ukb variants',len(ukb),flush=True)
outs=[]; stats=dict(panel=g,pvar=len(pv))
for c in [str(i) for i in range(1,23)]:
    f=pd.read_csv(f'{A}/s3/chr{c}.fate.tsv.gz',sep='\t',usecols=['pos38','id38','ref','alt','pos37','strand','snv',f'st_{g}',f'af_{g}'],dtype={'ref':str,'alt':str})
    f=f[f[f'st_{g}']!='absent']; f['chr']=c
    p=pv[pv.chr==c]
    m=p.merge(f,left_on=['chr','pos_hg19'],right_on=['chr','pos37'],how='left')
    # allele-set check (allowing strand complement)
    s1=(m.ref_hg19+m.alt_hg19); 
    same=((m.ref_hg19==m.ref)&(m.alt_hg19==m.alt))|((m.ref_hg19.str.translate(comp)==m.ref)&(m.alt_hg19.str.translate(comp)==m.alt))
    swap=((m.ref_hg19==m.alt)&(m.alt_hg19==m.ref))|((m.ref_hg19.str.translate(comp)==m.alt)&(m.alt_hg19.str.translate(comp)==m.ref))
    st=m[f'st_{g}']
    m['match']=np.where(st.eq('same')&same,'same',np.where(st.eq('swapped')&swap,'swapped',np.where(st.eq('pos_only'),'pos_only',np.where(m.pos38.isna(),'no_fate','allele_conflict'))))
    # one row per sid: prefer same > swapped > others
    m['rk']=m.match.map({'same':0,'swapped':1,'pos_only':2,'allele_conflict':3,'no_fate':4})
    m=m.sort_values(['sid','rk']).drop_duplicates('sid')
    outs.append(m)
V=pd.concat(outs,ignore_index=True)
stats.update(V.match.value_counts().to_dict())
# --- rescue variants the audit fate tables could not place (fate pos37 = 0): chain liftover + GRCh38 REF check ---
import bisect
CHAIN='/mnt/isilon/gandal_lab/globus/hoffman2_shared/refGenomes/hg19/GRCh37_to_GRCh38.chain.gz'
blocks={}
with gzip.open(CHAIN,'rt') as fch:
    cur=None
    for l in fch:
        x=l.split()
        if not x: continue
        if x[0]=='chain': cur=[x[2],int(x[5]),x[7],x[9],int(x[10]),int(x[8])]; continue
        size=int(x[0]); tn,ts,qn,qstr,qs,qsize=cur; blocks.setdefault(tn,[]).append((ts,ts+size,qn,qstr,qs,qsize))
        if len(x)==3: cur[1]=ts+size+int(x[1]); cur[4]=qs+size+int(x[2])
for k_ in blocks: blocks[k_].sort()
bstarts={k_:[b[0] for b in v] for k_,v in blocks.items()}
def lift(c,p):
    v=blocks.get(c)
    if v is None: return (None,None,None)
    i=bisect.bisect_right(bstarts[c],p-1)-1
    if i<0: return (None,None,None)
    ts,te,qn,qstr,qs,qsize=v[i]
    if not (ts<=p-1<te): return (None,None,None)
    qq=qs+(p-1-ts); return (qn,qq+1,qstr) if qstr=='+' else (qn,qsize-qq,qstr)
nf=V.match.eq('no_fate')
L=[lift(c,int(p)) for c,p in zip(V.loc[nf,'chr'],V.loc[nf,'pos_hg19'])]
lf=pd.DataFrame(L,index=V.index[nf],columns=['lchr','lpos','lstr'])
okl=lf.lchr.notna()&(lf.lchr==V.loc[nf,'chr'])&lf.lstr.eq('+')
cand=V.loc[nf][okl.values].copy(); cand['lpos']=lf.loc[okl,'lpos'].astype(int)
reg='\n'.join(f'chr{c}:{p}-{p+len(r_)-1}' for c,p,r_ in zip(cand.chr,cand.lpos,cand.ref_hg19))
open(f'{W}/{g}.rescue.reg','w').write(reg+'\n')
fa=sh(f'{ST} faidx /mnt/isilon/gandal_lab/shared/ref/UCSC/hg38.fa -r {W}/{g}.rescue.reg'); seqs=[]; cur=None
for l in fa.splitlines():
    if l.startswith('>'):
        if cur is not None: seqs.append(cur)
        cur=''
    else: cur+=l
seqs.append(cur); cand['fa']=[x.upper() for x in seqs]
good=cand.fa.eq(cand.ref_hg19)
gi=cand.index[good]
V.loc[gi,'match']='lifted_chain'; V.loc[gi,'pos38']=cand.loc[gi,'lpos']; V.loc[gi,'ref']=cand.loc[gi,'ref_hg19']; V.loc[gi,'alt']=cand.loc[gi,'alt_hg19']
stats.update(rescue_candidates=int(nf.sum()),rescue_lifted_same_chr_plus=int(okl.sum()),rescue_ref_match=int(good.sum()))
# embedded-hg38-position check for non-rs IDs (TOPMed chr:pos IDs carry the hg38 position)
emb=V.loc[gi,'sid'].str.extract(r'^chr[0-9XY]+:(\d+)$')[0].dropna().astype(int)
stats['rescue_nonrs_embedded_pos_agree']=f"{int((emb==V.loc[emb.index,'pos38'].astype(int)).sum())}/{len(emb)}"
print('rescue',{k_:stats[k_] for k_ in stats if k_.startswith('rescue')},flush=True)

ok=V.match.isin(['same','swapped','lifted_chain'])
V['pos_hg38']=V.pos38.astype('Int64')
V['effect_allele']=np.where(V.match.isin(['same','lifted_chain']),V.alt,np.where(V.match=='swapped',V.ref,None))
V['other_allele']=np.where(V.match.isin(['same','lifted_chain']),V.ref,np.where(V.match=='swapped',V.alt,None))
V['snp']=np.where(ok,V.chr+':'+V.pos_hg38.astype(str)+':'+V.ref.fillna('')+':'+V.alt.fillna(''),None)
V['is_indel']=(V.ref_hg19.str.len()!=1)|(V.alt_hg19.str.len()!=1)
V['indel_alleles_inverted']=V.match.eq('swapped')&V.is_indel   # release 2.1: SNVs are never flagged (5,882 were in 1.x/2.0)
# NOTE (release 2.1): 'swapped' palindromic SNVs on a minus-strand GRCh37->GRCh38 mapping are not true swaps; their effect/other labels
# below are inverted (hg19 ALT is the GRCh38 ALT). They are coloc_usable = FALSE; listed in 02-annotation/palindromic_swapped_snvs.tsv.gz.
V['strand_flip_hg19_to_hg38']=V.strand.eq(1)|V.strand.astype(str).isin(['-','1','True'])
V['rsid']=np.where(V.sid.str.startswith('rs'),V.sid,'')
V['alt_af_genotype_panel']=V[f'af_{g}']
k=V.chr+':'+V.pos_hg38.astype(str)+':'+np.minimum(V.effect_allele.fillna(''),V.other_allele.fillna(''))+':'+np.maximum(V.effect_allele.fillna(''),V.other_allele.fillna(''))
V['in_ukb_ld']=ok&k.isin(ukbkeys)
dup=V.snp.notna()&V.snp.duplicated(keep=False); stats['dup_hg38_snp']=int(dup.sum())
V['coloc_usable']=V.match.isin(['same','lifted_chain'])&~dup
cols=['sid','snp','rsid','chr','pos_hg19','pos_hg38','ref_hg19','alt_hg19','effect_allele','other_allele','is_indel','indel_alleles_inverted','strand_flip_hg19_to_hg38','match','alt_af_genotype_panel','in_ukb_ld','coloc_usable']
V=V.sort_values(['chr','pos_hg19'],key=lambda s: s.astype(int) if s.name=='chr' else s)
V[cols].to_csv(f'{W}/variants_{g}.tsv.gz',sep='\t',index=False,compression={'method':'gzip','compresslevel':4})
stats.update({'final_'+k_:int(v_) for k_,v_ in V.match.value_counts().items()}); stats.update(coloc_usable=int(V.coloc_usable.sum()),in_ukb_ld=int(V.in_ukb_ld.sum()),usable_in_ukb=int((V.coloc_usable&V.in_ukb_ld).sum()))
print(stats,flush=True)
# FASTA spot-check (1000 usable rows): hg19 ref vs GRCh37, hg38 ref vs GRCh38
rnd=V[V.coloc_usable].sample(1000,random_state=1)
def faref(fa,chrp,pos,lens):
    reg='\n'.join(f'{chrp}{c}:{p}-{p+l-1}' for c,p,l in zip(rnd.chr,pos,lens))
    open(f'{W}/{g}.reg','w').write(reg+'\n')
    out=sh(f'{ST} faidx {fa} -r {W}/{g}.reg'); seqs=[]; cur=None
    for l in out.splitlines():
        if l.startswith('>'): 
            if cur is not None: seqs.append(cur)
            cur=''
        else: cur+=l
    seqs.append(cur); return [s.upper() for s in seqs]
r37=faref('/mnt/isilon/gandal_lab/globus/hoffman2_shared/refGenomes/hg19/Gencode/GRCh37.primary_assembly.genome.fa','chr',rnd.pos_hg19,rnd.ref_hg19.str.len())
r38=faref('/mnt/isilon/gandal_lab/shared/ref/UCSC/hg38.fa','chr',rnd.pos_hg38.astype(int),rnd.other_allele.str.len())
stats['fasta_hg19_ref_match']=float(np.mean(np.array(r37)==rnd.ref_hg19.values)); stats['fasta_hg38_ref_match']=float(np.mean(np.array(r38)==rnd.other_allele.values))
print('fasta',stats['fasta_hg19_ref_match'],stats['fasta_hg38_ref_match'],flush=True)
# LD pgen with hg38 IDs (coloc_usable only)
L=f'{REL}/00_restricted/ld_genotypes'; os.makedirs(L,exist_ok=True)
V.loc[V.coloc_usable,'sid'].to_csv(f'{W}/{g}.extract',index=False,header=False)
sh(f'{PL} --pfile {A}/{g} --extract {W}/{g}.extract --make-pgen --out {W}/{g}.tmp --threads 1 --memory 6000')
body,nh=read_pvar(f'{W}/{g}.tmp.pvar')
hdr=[l for i,l in zip(range(nh),open(f'{W}/{g}.tmp.pvar'))]; mp=dict(zip(V.sid,V.snp)); body[2]=body[2].map(mp)
assert body[2].notna().all() and not body[2].duplicated().any()
with open(f'{L}/{g}.pvar','w') as fh: fh.writelines(hdr); body.to_csv(fh,sep='\t',index=False,header=False)
sh(f'cp {W}/{g}.tmp.pgen {L}/{g}.pgen && cp {W}/{g}.tmp.psam {L}/{g}.psam')
stats['ld_pgen_variants']=len(body)
# per-QTL-panel allele frequencies
P=pd.read_csv(f'{REL}/02-annotation/panels.tsv',sep='\t'); P=P[P.genotype_panel==g]
psam=pd.read_csv(f'{L}/{g}.psam',sep='\t',dtype=str); idcol=[c for c in psam.columns if c.lstrip('#')=='IID'][0]
for _,r in P.iterrows():
    s=[x.strip() for x in open(f"{REL}/{r.sample_list}") if x.strip()]
    keep=psam[psam[idcol].isin(s)]
    keep[[idcol]].to_csv(f'{W}/{r.qtl_type}_{r.panel}.keep',sep='\t',index=False,header=False)
    stats[f'n_keep_{r.qtl_type}_{r.panel}']=len(keep); stats[f'n_expected_{r.qtl_type}_{r.panel}']=int(r.N)
    sh(f'{PL} --pfile {L}/{g} --keep {W}/{r.qtl_type}_{r.panel}.keep --freq --out {W}/freq_{r.qtl_type}_{r.panel} --threads 1 --memory 4000')
pd.Series(stats).to_csv(f'{W}/stats_{g}.tsv',sep='\t',header=False); open(f'{W}/{g}.DONE','w').write('ok')
