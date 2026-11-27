#!/usr/bin/env python3
"""wen_coloc_locus.py - stage 2 of wen_coloc: one GWAS locus x every requested Wen panel and feature.

For each panel it writes the GWAS trait table, signed LD for the GWAS (UKB EUR 20k) and for the QTL (in-sample Wen
genotypes of that panel's own QTL samples), then one hub-runner config per feature with min P < feature_min_p in the
window, and runs all of them through wen_coloc_batch.R (the pinned hub colocalization runner, unmodified).
Usage: wen_coloc_locus.py <run_dir> <locus_id>
"""
import sys, os, json, subprocess, shutil, numpy as np, pandas as pd
here=os.path.dirname(os.path.abspath(__file__)); CFG=json.load(open(f'{here}/wen_coloc_config.json'))
run,lid=sys.argv[1],sys.argv[2]; RUN=json.load(open(f'{run}/run_settings.json')); D={**CFG['defaults'],**RUN.get('overrides',{})}
REL=CFG['release_root']; PL=CFG['plink2']; TBX=CFG['tabix']
L=pd.read_csv(f'{run}/loci.tsv',sep='\t',dtype={'chr':str}).set_index('locus').loc[lid]
c,lead=str(L.chr),int(L.lead_pos); s0,e0=int(L.start),int(L.end); W=int(D['window'])
# significant-SNP span of the locus (v1.1 loci); user loci and v1.0 loci fall back to the lead position
sg0=int(L.sig_start) if 'sig_start' in L and pd.notna(L.sig_start) else lead
sg1=int(L.sig_end) if 'sig_end' in L and pd.notna(L.sig_end) else lead
LD=f'{run}/loci/{lid}'; os.makedirs(LD,exist_ok=True)
def sh(cmd): return subprocess.run(cmd,shell=True,check=True,capture_output=True,text=True,executable='/bin/bash').stdout
def tabix(fn,cols):
    out=sh(f'{TBX} {fn} {c}:{s0}-{e0}')
    return pd.read_csv(pd.io.common.StringIO(out),sep='\t',header=None,names=cols,dtype=str) if out else pd.DataFrame(columns=cols)
# ---- GWAS side ----
import gzip
with gzip.open(f'{run}/gwas.GRCh38.tsv.bgz','rt') as fh: gh=fh.readline().rstrip('\n').split('\t')
g=tabix(f'{run}/gwas.GRCh38.tsv.bgz',gh)
for k in ['pos','beta','se','maf']:
    if k in g: g[k]=pd.to_numeric(g[k],errors='coerce')
g=g[g.in_ukb.eq('True')].drop_duplicates('key')
if len(g)>D['max_ld_snps']: g=g.sort_values('se').head(int(D['max_ld_snps']))   # never expected at +-500 kb, MAF>=1%
status=dict(locus=lid,chr=c,lead_pos=lead,start=s0,end=e0,gwas_snps_in_window_ukb=len(g))
if len(g)<D['min_snps']:
    status['status']='too_few_gwas_snps'; json.dump(status,open(f'{LD}/locus_status.json','w')); sys.exit(0)
t1=pd.DataFrame({'snp':g.key,'chr':c,'position':g.pos.astype(int),'effect_allele':g.ea,'other_allele':g.oa,'beta':g.beta,'se':g.se})
if 'maf' in g and g['maf'].notna().all(): t1['maf']=g['maf'].clip(lower=1e-6,upper=0.5)
t1.to_csv(f'{LD}/gwas_trait.tsv',sep='\t',index=False)
open(f'{LD}/verified_palindromes.txt','w').write(''.join(k+'\n' for k in g.loc[g.pal_verified.astype(str).eq('True'),'key']))
def write_ld(pfile,ids,keys,chrs,poss,counted,other,prefix,keep=None):
    pd.Series(ids).to_csv(f'{prefix}.ids',index=False,header=False)
    kp=f'--keep {keep}' if keep else ''
    sh(f'{PL} --pfile {pfile} {kp} --extract {prefix}.ids --r-unphased square bin ref-based --threads 1 --memory 3000 --out {prefix}')
    vars_=[l.strip() for l in open(f'{prefix}.unphased.vcor1.bin.vars')]
    n=len(vars_); R=np.fromfile(f'{prefix}.unphased.vcor1.bin',dtype=np.float64).reshape(n,n)
    R=np.nan_to_num(R,nan=0.0); np.fill_diagonal(R,1.0); R=(R+R.T)/2
    m=pd.DataFrame({'id':ids,'snp':keys,'chr':chrs,'position':poss,'counted_allele':counted,'other_allele':other}).drop_duplicates('id').set_index('id').loc[vars_]
    np.savetxt(f'{prefix}.r.tsv',R,fmt='%.10g',delimiter='\t')
    m[['snp','chr','position','counted_allele','other_allele']].to_csv(f'{prefix}.variants.tsv',sep='\t',index=False)
    for f in ('.unphased.vcor1.bin','.ids'): 
        if os.path.exists(prefix+f): os.remove(prefix+f)
    return m, R
def write_ld_imputed(pfile,ids,keys,chrs,poss,prefix):
    """LD r from one complete genotype matrix: missing calls are mean-imputed per variant, so r is PSD by construction
    (pairwise-complete r from plink2 is not PSD when calls are missing, as in the UKB EUR 20k hard-call panel)."""
    pd.Series(ids).to_csv(f'{prefix}.ids',index=False,header=False)
    sh(f'{PL} --pfile {pfile} --extract {prefix}.ids --export Av --threads 1 --memory 3000 --out {prefix}')
    tw=pd.read_csv(f'{prefix}.traw',sep='\t')
    meta=tw[['SNP','COUNTED','ALT']]; X=tw.iloc[:,6:].to_numpy(dtype=np.float64)
    mu=np.nanmean(X,axis=1,keepdims=True); X=np.where(np.isnan(X),mu,X)-mu
    sd=np.sqrt((X**2).sum(1)); ok=sd>0; X[ok]/=sd[ok,None]; X[~ok]=0
    R=X@X.T; np.fill_diagonal(R,1.0); R=np.clip((R+R.T)/2,-1,1)
    km=pd.DataFrame({'id':ids,'snp':keys,'chr':chrs,'position':poss}).drop_duplicates('id').set_index('id').loc[meta.SNP.values]
    m=km.assign(counted_allele=meta.COUNTED.values,other_allele=meta.ALT.values)
    np.savetxt(f'{prefix}.r.tsv',R,fmt='%.10g',delimiter='\t')
    m[['snp','chr','position','counted_allele','other_allele']].to_csv(f'{prefix}.variants.tsv',sep='\t',index=False)
    for f in ('.traw','.ids'):
        if os.path.exists(prefix+f): os.remove(prefix+f)
    return m, R
gm,GR=write_ld_imputed(CFG['ukb_ld_pfile'],g.uid.values,g.key.values,c,g.pos.astype(int).values,f'{LD}/ld_gwas_ukb')
# r2 of every GWAS-trait SNP to the trait's lead (max |beta/se|, as the runner defines it), from the same UKB LD
lead_i=int(np.argmax(np.abs(t1.beta.values/t1.se.values))); li=list(gm.snp.values).index(t1.snp.values[lead_i])
pd.DataFrame({'snp':gm.snp.values,'r2':np.round(GR[li,:]**2,8)}).to_csv(f'{LD}/gwas_lead_r2.tsv',sep='\t',index=False)
lead_key=L.get('lead_key') if 'lead_key' in L else None
PROX={}
def prox_file(rs_,re_):
    # r2 (UKB) of every GWAS SNP in [rs_, re_] to the GWAS lead of that region (max |beta/se|, as the runner defines it)
    if (rs_,re_) in PROX: return PROX[(rs_,re_)]
    m_=(t1.position>=rs_)&(t1.position<=re_)
    if m_.sum()<D['min_snps']: PROX[(rs_,re_)]=None; return None
    sub1=t1[m_&t1.snp.isin(ukb_idx)]; li_=ukb_idx[sub1.snp.values[int(np.argmax(np.abs(sub1.beta.values/sub1.se.values)))]]
    ii=[ukb_idx[k] for k in sub1.snp.values]
    fn=f'{LD}/gwas_lead_r2_{rs_}_{re_}.tsv'
    pd.DataFrame({'snp':sub1.snp.values,'r2':np.round(GR[li_,ii]**2,8)}).to_csv(fn,sep='\t',index=False)
    PROX[(rs_,re_)]=fn; return fn
# ---- panels ----
P=pd.read_csv(f'{REL}/02-annotation/panels.tsv',sep='\t'); P=P[P.coloc_ready]
want=RUN.get('panels','all'); P=P if want=='all' else P[(P.qtl_type+'_'+P.panel).isin(want.split(','))]
FEAT={}
def feat_pos(q):
    if q not in FEAT:
        f=pd.read_csv(f"{REL}/02-annotation/features_{dict(eqtl='genes',isoqtl='isoforms',sqtl='introns')[q]}.tsv.gz",sep='\t',dtype=str)
        pos=f.tss_hg38 if 'tss_hg38' in f else f.start_hg38
        FEAT[q]=pd.Series(pd.to_numeric(pos,errors='coerce').values,index=f.feature_id).to_dict()
    return FEAT[q]
COLS=['chrom','pos','snp','effect_allele','other_allele','feature_id','gene_symbol','ensg','modality','beta','se','z','p_value','maf','n','dataset','variant_id','rsid','pos_hg19','tss_dist','coloc_usable']
pairs=[]; cov=[]
ukb_idx={k:i for i,k in enumerate(gm.snp.values)}
for r in P.itertuples():
    tag=f'{r.qtl_type}_{r.panel}'
    q=tabix(f'{REL}/01-coloc-ready/{tag}.GRCh38.tsv.gz',COLS)
    q=q[q.coloc_usable.eq('TRUE')].copy()
    q['key']=c+':'+q.pos+':'+np.minimum(q.effect_allele,q.other_allele)+':'+np.maximum(q.effect_allele,q.other_allele)
    q=q[q.key.isin(ukb_idx)]
    for k in ['pos','beta','se','maf','p_value']: q[k]=pd.to_numeric(q[k],errors='coerce')
    # coverage of the GWAS lead in this panel
    pk=set(q.key); rowc=dict(locus=lid,panel=tag,lead_key=lead_key,lead_in_gwas_ukb=bool(lead_key in ukb_idx),lead_tested_in_panel=bool(lead_key in pk))
    if lead_key in ukb_idx and len(pk):
        li=ukb_idx[lead_key]; cand=[k for k in pk if k!=lead_key]
        if cand:
            r2=np.array([GR[li,ukb_idx[k]]**2 for k in cand]); j=int(r2.argmax()); rowc.update(best_proxy=cand[j],best_proxy_r2=float(round(r2[j],4)))
    cov.append(rowc)
    if not len(q): continue
    fp=feat_pos(r.qtl_type)
    mp=q.groupby('feature_id').p_value.min()
    fpos=pd.Series({f:fp.get(f,np.nan) for f in mp.index})
    dist=np.maximum(0,np.maximum(sg0-fpos,fpos-sg1))   # distance from TSS/intron start to the nearest significant GWAS SNP span
    sel=mp[(mp<D['feature_min_p'])&(dist<=D.get('feature_max_dist',W))].index   # a significant SNP lies inside the feature's +-1 Mb cis window
    if not len(sel): continue
    qv=q.drop_duplicates('key'); wid=qv.snp.str.split(':',expand=True)       # Wen ID = chr:pos:REF(hg38):ALT
    wm,_=write_ld(f"{REL}/00_restricted/ld_genotypes/{r.genotype_panel}",qv.snp.values,qv.key.values,c,qv.pos.astype(int).values,
                  wid[2].values,wid[3].values,f'{LD}/ld_{tag}',keep=f"{REL}/{r.sample_list}")
    for f in sel:
        sub=q[q.feature_id==f].drop_duplicates('key')
        # per-pair region = locus window intersected with this feature's tested cis SNPs, so the runner's overlap check compares
        # like with like (in a wide locus a feature's +-1 Mb cis window covers only part of the window)
        rs_,re_=max(s0,int(sub.pos.min())),min(e0,int(sub.pos.max()))
        pf_=prox_file(rs_,re_)
        if pf_ is None: continue
        tf=f'{LD}/qtl_{tag}__{f.replace(":","_")}.tsv'
        pd.DataFrame({'snp':sub.key,'chr':c,'position':sub.pos.astype(int),'effect_allele':sub.effect_allele,'other_allele':sub.other_allele,
                      'beta':sub.beta,'se':sub.se,'maf':sub.maf.clip(lower=1e-6,upper=0.5)}).to_csv(tf,sep='\t',index=False)
        anc_q=r.ancestry
        t1spec={'file':f'{LD}/gwas_trait.tsv','type':RUN['type'],'N':RUN['N'],'build':'GRCh38','ancestry':'EUR','source':RUN['gwas_source'],
                'ld':{'matrix':f'{LD}/ld_gwas_ukb.r.tsv','variants':f'{LD}/ld_gwas_ukb.variants.tsv','build':'GRCh38','ancestry':'EUR','measure':'signed_r',
                      'source':'UKB app104375 EUR 20k unrelated, GRCh38 pgen; Pearson r of mean-imputed allele counts (plink2 --export traw; counted allele from COUNTED)'}}
        if RUN['type']=='cc' and RUN.get('s'): t1spec['s']=RUN['s']
        if RUN['type']=='quant' and RUN.get('sdY'): t1spec['sdY']=RUN['sdY']
        cfgp={'method':'susie','build':'GRCh38','region':{'chr':c,'start':rs_,'end':re_},'L':D['L'],'p1':D['p1'],'p2':D['p2'],'p12':D['p12'],
              'p12_grid':D['p12_grid'],'h4_threshold':D['h4_threshold'],'min_snps':D['min_snps'],'min_overlap':D['min_overlap'],
              'min_association_coverage':D['min_association_coverage'],'max_s':D['max_s'],'trait1':t1spec,
              'trait2':{'file':tf,'type':'quant','N':int(r.N),'sdY':1,'build':'GRCh38','ancestry':anc_q,
                        'source':f'Wen et al. 2024 Science fetal brain {r.qtl_type} {r.panel} (N={r.N}, {r.n_hcp} HCP); wen-science-2024 release',
                        'ld':{'matrix':f'{LD}/ld_{tag}.r.tsv','variants':f'{LD}/ld_{tag}.variants.tsv','build':'GRCh38','ancestry':anc_q,'measure':'signed_r',
                              'source':f'in-sample Wen genotypes ({r.genotype_panel} VCF), this panel\'s {r.N} QTL samples; plink2 --r-unphased square bin ref-based (counted = REF)'}}}
        pid=f'{tag}__{f.replace(":","_")}'
        if D.get('gwas_proxy_r2'): cfgp['association_gate']={'trait1':{'proxy_r2_file':pf_,'min_proxy_r2':D['gwas_proxy_r2']}}
        cfgp['verified_palindromes']=f'{LD}/verified_palindromes.txt'   # GWAS: UKB-frequency checked; Wen: hg38-FASTA REF (all coloc_usable)
        json.dump(cfgp,open(f'{LD}/cfg_{pid}.json','w'),indent=1)
        pairs.append(dict(pair=pid,panel=tag,feature_id=f,gene_symbol=sub.gene_symbol.iloc[0],ensg=sub.ensg.iloc[0],qtl_min_p_window=float(mp[f]),
                          config=f'{LD}/cfg_{pid}.json',out=f'{LD}/runs/{pid}'))
pd.DataFrame(cov).to_csv(f'{LD}/coverage.tsv',sep='\t',index=False)
pp=pd.DataFrame(pairs); pp.to_csv(f'{LD}/pairs.tsv',sep='\t',index=False)
status.update(n_pairs=len(pp))
if len(pp):
    subprocess.run(f"{CFG['rscript']} {here}/wen_coloc_batch.R {CFG['hub_runner']} {LD}/pairs.tsv {LD}/results.tsv",shell=True,check=True)
    # r2 (UKB EUR 20k) between the GWAS credible-set lead (hit1) and the QTL credible-set lead (hit2) of each row
    rs=pd.read_csv(f'{LD}/results.tsv',sep='\t')
    if 'hit1' in rs and 'hit2' in rs:
        def r2h(h1,h2):
            i,j=ukb_idx.get(h1),ukb_idx.get(h2)
            return round(float(GR[i,j]**2),4) if i is not None and j is not None else np.nan
        rs['hits_r2_ukb']=[r2h(h1,h2) if isinstance(h1,str) and isinstance(h2,str) else np.nan for h1,h2 in zip(rs.hit1,rs.hit2)]
        rs.to_csv(f'{LD}/results.tsv',sep='\t',index=False)
status['status']='done'; json.dump(status,open(f'{LD}/locus_status.json','w'),default=str)
if not RUN.get('keep_ld',False):
    for f in os.listdir(LD):
        if f.endswith('.r.tsv'): os.remove(f'{LD}/{f}')
