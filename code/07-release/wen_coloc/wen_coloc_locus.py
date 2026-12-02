#!/usr/bin/env python3
"""wen_coloc_locus.py - stage 2 of wen_coloc: one GWAS locus x every requested Wen panel and feature.

For each panel it writes the GWAS trait table, signed LD for the GWAS (UKB EUR 20k) and for the QTL (in-sample Wen
genotypes of that panel's own QTL samples), then one hub-runner config per feature with min P < feature_min_p in the
window, and runs all of them through wen_coloc_batch.R (the pinned hub colocalization runner with the opt-in patches
listed in hub_colocalization/PATCHES.md).
v1.2 (2026-11-30): the QTL trait table holds every coloc-usable tested variant of the feature in the window (v1.1 kept only
variants shared with the GWAS and UKB, so the runner's QTL lead / ABF-mass gate could not see QTL evidence elsewhere); the variant-overlap minimum
applies to the GWAS side only (min_overlap_traits); QTL LD is mean-imputed Pearson r on the panel's samples; per-pair flags
gwas_locus_lead_in_span, gwas_region_lead_in_ukb, qtl_lead_shared; per-row hits_r2_qtl_panel and low_cs_lead_r2.
QTL-side proxy gate (qtl_proxy_r2, default 0.8): the QTL trait passes if its lead or a shared SNP with r2 >= 0.8 to it
(in-sample LD of the panel's QTL samples) is retained, as the GWAS side does with UKB EUR LD (gwas_proxy_r2).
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
g=g.drop_duplicates('key')
g_all=g[g.beta.notna()&g.se.notna()&(g.se>0)].copy()   # every GWAS SNP in the window, UKB-matched or not (regional-lead flag)
g=g[g.in_ukb.eq('True')]
status=dict(locus=lid,chr=c,lead_pos=lead,start=s0,end=e0,gwas_snps_in_window_ukb=len(g))
if len(g)>D['max_ld_snps']:
    # automatic loci are split below this limit; a user window this dense is refused rather than silently truncated
    status['status']='too_many_gwas_snps'
    status['message']=(f"{len(g)} UKB-matched GWAS SNPs in {c}:{s0}-{e0} exceed max_ld_snps={int(D['max_ld_snps'])}; "
                       "narrow this --loci window or split it")
    json.dump(status,open(f'{LD}/locus_status.json','w')); sys.stderr.write(status['message']+'\n'); sys.exit(0)
if len(g)<D['min_snps']:
    status['status']='too_few_gwas_snps'; json.dump(status,open(f'{LD}/locus_status.json','w')); sys.exit(0)
t1=pd.DataFrame({'snp':g.key,'chr':c,'position':g.pos.astype(int),'effect_allele':g.ea,'other_allele':g.oa,'beta':g.beta,'se':g.se})
if 'maf' in g and g['maf'].notna().all(): t1['maf']=g['maf'].clip(lower=1e-6,upper=0.5)
t1.to_csv(f'{LD}/gwas_trait.tsv',sep='\t',index=False)
open(f'{LD}/verified_palindromes.txt','w').write(''.join(k+'\n' for k in g.loc[g.pal_verified.astype(str).eq('True'),'key']))
def write_ld_imputed(pfile,ids,keys,chrs,poss,prefix,keep=None,id_alleles=None):
    """Signed LD r from one complete genotype matrix: missing calls are mean-imputed per variant and variants with no
    variance in the sample subset get r = 0 to every other variant, so r is PSD by construction (pairwise-complete r from
    plink2 is not PSD when calls are missing, as in the UKB EUR 20k hard-call panel).
    keep: sample list (QTL panels: that panel's own QTL samples).
    id_alleles: {pvar ID: (REF, ALT)} from the GRCh38 variant ID. When given, the counted allele is reported by its role in the
    pvar (REF or ALT) translated to the ID alleles, never by string: the release LD pvar can carry hg19-strand allele strings,
    and for a minus-strand palindromic SNP the strings of the two alleles are swapped between builds."""
    pd.Series(ids).to_csv(f'{prefix}.ids',index=False,header=False)
    kp=f'--keep {keep}' if keep else ''
    sh(f'{PL} --pfile {pfile} {kp} --extract {prefix}.ids --export Av --threads 1 --memory 3000 --out {prefix}')
    tw=pd.read_csv(f'{prefix}.traw',sep='\t')
    meta=tw[['SNP','COUNTED','ALT']]; X=tw.iloc[:,6:].to_numpy(dtype=np.float64)
    mu=np.nanmean(X,axis=1,keepdims=True); X=np.where(np.isnan(X),mu,X)-mu
    sd=np.sqrt((X**2).sum(1)); ok=sd>0; X[ok]/=sd[ok,None]; X[~ok]=0
    R=X@X.T; np.fill_diagonal(R,1.0); R=np.clip((R+R.T)/2,-1,1)
    km=pd.DataFrame({'id':ids,'snp':keys,'chr':chrs,'position':poss}).drop_duplicates('id').set_index('id').loc[meta.SNP.values]
    if id_alleles is None:
        m=km.assign(counted_allele=meta.COUNTED.values,other_allele=meta.ALT.values)
    else:
        sh(f'{PL} --pfile {pfile} --extract {prefix}.ids --make-just-pvar --threads 1 --memory 3000 --out {prefix}.al')
        nmeta=0
        with open(f'{prefix}.al.pvar') as fh:
            for l in fh:
                if l.startswith('##'): nmeta+=1
                else: break
        pv=pd.read_csv(f'{prefix}.al.pvar',sep='\t',skiprows=nmeta,dtype=str)
        pv.columns=[x.lstrip('#') for x in pv.columns]
        pref=dict(zip(pv.ID,pv.REF)); palt=dict(zip(pv.ID,pv.ALT))
        is_ref=np.array([cnt==pref[s] for s,cnt in zip(meta.SNP,meta.COUNTED)])
        is_alt=np.array([cnt==palt[s] for s,cnt in zip(meta.SNP,meta.COUNTED)])
        assert (is_ref^is_alt).all(), 'counted allele is not exactly one of the pvar alleles'
        r38=np.array([id_alleles[s][0] for s in meta.SNP]); a38=np.array([id_alleles[s][1] for s in meta.SNP])
        m=km.assign(counted_allele=np.where(is_ref,r38,a38),other_allele=np.where(is_ref,a38,r38))
        for f in ('.al.pvar','.al.log'):
            if os.path.exists(prefix+f): os.remove(prefix+f)
    np.savetxt(f'{prefix}.r.tsv',R,fmt='%.10g',delimiter='\t')
    np.save(f'{prefix}.r.npy',R.astype(np.float32))   # compact copy for the credible-set-lead r2 columns; removed with .r.tsv
    m[['snp','chr','position','counted_allele','other_allele']].to_csv(f'{prefix}.variants.tsv',sep='\t',index=False)
    for f in ('.traw','.ids','.log'):
        if os.path.exists(prefix+f): os.remove(prefix+f)
    return m, R
def standardized_genotypes(pfile,ids,prefix,keep=None):
    """Mean-imputed, centred, unit-norm allele-count rows (one per pvar ID; zero-variance rows = 0) for the QTL-side proxy gate:
    r between two variants = dot product of their rows, the same r as write_ld_imputed. Allele orientation does not matter (r2)."""
    pd.Series(ids).drop_duplicates().to_csv(f'{prefix}.ids',index=False,header=False)
    kp=f'--keep {keep}' if keep else ''
    sh(f'{PL} --pfile {pfile} {kp} --extract {prefix}.ids --export Av --threads 1 --memory 3000 --out {prefix}')
    tw=pd.read_csv(f'{prefix}.traw',sep='\t'); X=tw.iloc[:,6:].to_numpy(dtype=np.float64)
    mu=np.nanmean(X,axis=1,keepdims=True); X=np.where(np.isnan(X),mu,X)-mu
    sd=np.sqrt((X**2).sum(1)); ok=sd>0; X[ok]/=sd[ok,None]; X[~ok]=0
    for f in ('.traw','.ids','.log'):
        if os.path.exists(prefix+f): os.remove(prefix+f)
    return X.astype(np.float32),{k:i for i,k in enumerate(tw.SNP.values)}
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
gpos=g_all.pos.values.astype(int); gz=np.abs(g_all.beta.values/g_all.se.values); guk=g_all.in_ukb.eq('True').values
def gwas_region_lead(rs_,re_):
    """Max-|z| GWAS SNP among ALL GWAS SNPs in [rs_, re_] (UKB-matched or not) and whether it is in the UKB LD panel.
    The runner sees only UKB-matched GWAS SNPs, so a regional lead missing from UKB is silently replaced by its best neighbour."""
    m_=(gpos>=rs_)&(gpos<=re_)
    if not m_.any(): return None,None
    j=np.flatnonzero(m_)[int(np.argmax(gz[m_]))]
    return g_all.key.values[j],bool(guk[j])
for r in P.itertuples():
    tag=f'{r.qtl_type}_{r.panel}'
    q=tabix(f'{REL}/01-coloc-ready/{tag}.GRCh38.tsv.gz',COLS)
    q=q[q.coloc_usable.eq('TRUE')].copy()
    q['key']=c+':'+q.pos+':'+np.minimum(q.effect_allele,q.other_allele)+':'+np.maximum(q.effect_allele,q.other_allele)
    for k in ['pos','beta','se','maf','p_value']: q[k]=pd.to_numeric(q[k],errors='coerce')
    # v1.2: the QTL side is NOT pre-filtered to GWAS-and-UKB variants. Every coloc-usable tested variant (indels, variants missing
    # from the GWAS or from UKB EUR 20k) goes into trait2, so the runner's trait2 lead + ABF-mass gate sees the QTL's true lead.
    q['shared']=q.key.isin(ukb_idx)   # can be shared with trait1 (GWAS SNPs are UKB-matched by construction)
    # coverage of the GWAS lead in this panel
    pk=set(q.key); pks=set(q.key[q.shared])
    rowc=dict(locus=lid,panel=tag,lead_key=lead_key,lead_in_gwas_ukb=bool(lead_key in ukb_idx),lead_tested_in_panel=bool(lead_key in pk),
              qtl_variants_window=len(pk),qtl_variants_shared=len(pks))
    if lead_key in ukb_idx and len(pks):
        li=ukb_idx[lead_key]; cand=[k for k in pks if k!=lead_key]
        if cand:
            r2=np.array([GR[li,ukb_idx[k]]**2 for k in cand]); j=int(r2.argmax()); rowc.update(best_proxy=cand[j],best_proxy_r2=float(round(r2[j],4)))
    cov.append(rowc)
    if len(pks)<D['min_snps']: continue   # no pair could reach min_snps shared variants
    fp=feat_pos(r.qtl_type)
    mp=q.groupby('feature_id').p_value.min()                       # feature selection on every tested variant in the window
    fpos=pd.Series({f:fp.get(f,np.nan) for f in mp.index})
    dist=np.maximum(0,np.maximum(sg0-fpos,fpos-sg1))   # distance from TSS/intron start to the nearest significant GWAS SNP span
    sel=mp[(mp<D['feature_min_p'])&(dist<=D.get('feature_max_dist',W))].index   # a significant SNP lies inside the feature's +-1 Mb cis window
    if not len(sel): continue
    # in-sample QTL LD only for variants that can be shared with the GWAS (the runner orients LD on shared variants only),
    # so the matrix stays within the runner's 10,000-variant limit
    qv=q[q.shared].drop_duplicates('key'); wid=qv.snp.str.split(':',expand=True)       # Wen ID = chr:pos:REF(hg38):ALT
    wm,_=write_ld_imputed(f"{REL}/00_restricted/ld_genotypes/{r.genotype_panel}",qv.snp.values,qv.key.values,c,qv.pos.astype(int).values,
                          f'{LD}/ld_{tag}',keep=f"{REL}/{r.sample_list}",id_alleles=dict(zip(qv.snp,zip(wid[2],wid[3]))))
    if D.get('qtl_proxy_r2'):   # QTL-side proxy gate: r2 of every trait2 SNP to the trait2 lead, in this panel's own QTL samples
        qa=q.drop_duplicates('key'); key2wid=dict(zip(qa.key,qa.snp))
        XA,ixA=standardized_genotypes(f"{REL}/00_restricted/ld_genotypes/{r.genotype_panel}",qa.snp.values,f'{LD}/gt_{tag}',keep=f"{REL}/{r.sample_list}")
    for f in sel:
        sub=q[q.feature_id==f].drop_duplicates('key')
        # per-pair region = locus window intersected with this feature's tested cis SNPs (all of them), so the runner's
        # overlap check compares like with like (in a wide locus a feature's +-1 Mb cis window covers only part of the window)
        rs_,re_=max(s0,int(sub.pos.min())),min(e0,int(sub.pos.max()))
        pf_=prox_file(rs_,re_)
        if pf_ is None: continue
        tf=f'{LD}/qtl_{tag}__{f.replace(":","_")}.tsv'
        sub_r=sub[(sub.pos>=rs_)&(sub.pos<=re_)]
        pd.DataFrame({'snp':sub_r.key,'chr':c,'position':sub_r.pos.astype(int),'effect_allele':sub_r.effect_allele,'other_allele':sub_r.other_allele,
                      'beta':sub_r.beta,'se':sub_r.se,'maf':sub_r.maf.clip(lower=1e-6,upper=0.5)}).to_csv(tf,sep='\t',index=False)
        anc_q=r.ancestry
        t1spec={'file':f'{LD}/gwas_trait.tsv','type':RUN['type'],'N':RUN['N'],'build':'GRCh38','ancestry':'EUR','source':RUN['gwas_source'],
                'ld':{'matrix':f'{LD}/ld_gwas_ukb.r.tsv','variants':f'{LD}/ld_gwas_ukb.variants.tsv','build':'GRCh38','ancestry':'EUR','measure':'signed_r',
                      'source':'UKB app104375 EUR 20k unrelated, GRCh38 pgen; Pearson r of mean-imputed allele counts (plink2 --export traw; counted allele from COUNTED)'}}
        if RUN['type']=='cc' and RUN.get('s'): t1spec['s']=RUN['s']
        if RUN['type']=='quant' and RUN.get('sdY'): t1spec['sdY']=RUN['sdY']
        cfgp={'method':'susie','build':'GRCh38','region':{'chr':c,'start':rs_,'end':re_},'L':D['L'],'p1':D['p1'],'p2':D['p2'],'p12':D['p12'],
              'p12_grid':D['p12_grid'],'h4_threshold':D['h4_threshold'],'min_snps':D['min_snps'],'min_overlap':D['min_overlap'],
              'min_overlap_traits':list(D.get('min_overlap_traits',['trait1','trait2'])),
              'min_association_coverage':D['min_association_coverage'],'max_s':D['max_s'],'trait1':t1spec,
              'trait2':{'file':tf,'type':'quant','N':int(r.N),'sdY':1,'build':'GRCh38','ancestry':anc_q,
                        'source':f'Wen et al. 2024 Science fetal brain {r.qtl_type} {r.panel} (N={r.N}, {r.n_hcp} HCP); wen-science-2024 release',
                        'ld':{'matrix':f'{LD}/ld_{tag}.r.tsv','variants':f'{LD}/ld_{tag}.variants.tsv','build':'GRCh38','ancestry':anc_q,'measure':'signed_r',
                              'source':f'in-sample Wen genotypes ({r.genotype_panel}), this panel\'s {r.N} QTL samples; Pearson r of mean-imputed allele counts '
                                       '(plink2 --export Av --keep; counted allele by REF/ALT role, alleles from the GRCh38 ID)'}}}
        pid=f'{tag}__{f.replace(":","_")}'
        if D.get('gwas_proxy_r2'): cfgp['association_gate']={'trait1':{'proxy_r2_file':pf_,'min_proxy_r2':D['gwas_proxy_r2']}}
        zq=np.abs(sub_r.beta.values/sub_r.se.values); qli=int(np.nanargmax(zq)) if len(sub_r) else None   # the runner's trait2 lead
        if D.get('qtl_proxy_r2') and qli is not None:
            li_=ixA.get(key2wid.get(sub_r.key.values[qli]))
            rows_=[ixA.get(key2wid.get(k)) for k in sub_r.key.values]
            r2q=np.array([float(XA[j]@XA[li_])**2 if (j is not None and li_ is not None) else 0.0 for j in rows_])
            r2q=np.clip(r2q,0,1); r2q[qli]=1.0
            qf_=f'{LD}/qtl_lead_r2_{pid}.tsv'
            pd.DataFrame({'snp':sub_r.key.values,'r2':np.round(r2q,8)}).drop_duplicates('snp').to_csv(qf_,sep='\t',index=False)
            cfgp.setdefault('association_gate',{})['trait2']={'proxy_r2_file':qf_,'min_proxy_r2':D['qtl_proxy_r2']}
        cfgp['verified_palindromes']=f'{LD}/verified_palindromes.txt'   # GWAS: UKB-frequency checked; Wen: hg38-FASTA REF (all coloc_usable)
        json.dump(cfgp,open(f'{LD}/cfg_{pid}.json','w'),indent=1)
        rl,rl_ukb=gwas_region_lead(rs_,re_)
        qlead=sub_r.iloc[qli] if qli is not None else None   # same lead as the runner (max |beta/se| in the pair span)
        pairs.append(dict(pair=pid,panel=tag,feature_id=f,gene_symbol=sub.gene_symbol.iloc[0],ensg=sub.ensg.iloc[0],qtl_min_p_window=float(mp[f]),
                          region_start=rs_,region_end=re_,gwas_locus_lead_in_span=bool(rs_<=lead<=re_),
                          gwas_region_lead=rl,gwas_region_lead_in_ukb=rl_ukb,
                          qtl_variants_pair=len(sub_r),qtl_variants_pair_shared=int(sub_r.shared.sum()),
                          qtl_lead_variant=None if qlead is None else qlead.key,qtl_lead_shared=None if qlead is None else bool(qlead.shared),
                          config=f'{LD}/cfg_{pid}.json',out=f'{LD}/runs/{pid}'))
pd.DataFrame(cov).to_csv(f'{LD}/coverage.tsv',sep='\t',index=False)
pp=pd.DataFrame(pairs); pp.to_csv(f'{LD}/pairs.tsv',sep='\t',index=False)
status.update(n_pairs=len(pp))
if len(pp):
    subprocess.run(f"{CFG['rscript']} {here}/wen_coloc_batch.R {CFG['hub_runner']} {LD}/pairs.tsv {LD}/results.tsv",shell=True,check=True)
    # r2 between the GWAS credible-set lead (hit1) and the QTL credible-set lead (hit2) of each row: UKB EUR 20k, and the QTL panel's
    # own in-sample LD (the UKB value is ancestry-mismatched for AMR/AFR panels)
    rs=pd.read_csv(f'{LD}/results.tsv',sep='\t')
    if 'hit1' in rs and 'hit2' in rs:
        def r2h(h1,h2):
            i,j=ukb_idx.get(h1),ukb_idx.get(h2)
            return round(float(GR[i,j]**2),4) if i is not None and j is not None else np.nan
        rs['hits_r2_ukb']=[r2h(h1,h2) if isinstance(h1,str) and isinstance(h2,str) else np.nan for h1,h2 in zip(rs.hit1,rs.hit2)]
        panel_of=dict(zip(pp.pair,pp.panel)); PLD={}
        def r2p(pair,h1,h2):
            if not (isinstance(h1,str) and isinstance(h2,str)): return np.nan
            tag=panel_of.get(pair)
            if tag not in PLD:
                fn=f'{LD}/ld_{tag}.r.npy'
                PLD[tag]=None if not os.path.exists(fn) else ({k:i for i,k in enumerate(pd.read_csv(f'{LD}/ld_{tag}.variants.tsv',sep='\t').snp)},np.load(fn,mmap_mode='r'))
            if PLD[tag] is None: return np.nan
            ix,M=PLD[tag]; i,j=ix.get(h1),ix.get(h2)
            return round(float(M[i,j])**2,4) if i is not None and j is not None else np.nan
        rs['hits_r2_qtl_panel']=[r2p(p_,h1,h2) for p_,h1,h2 in zip(rs.pair,rs.hit1,rs.hit2)]
        mn=rs[['hits_r2_ukb','hits_r2_qtl_panel']].min(axis=1,skipna=True)   # either panel says the two leads are not linked
        rs['low_cs_lead_r2']=(mn<0.5).astype(object).where(mn.notna(),None)
        rs.to_csv(f'{LD}/results.tsv',sep='\t',index=False)
status['status']='done'; json.dump(status,open(f'{LD}/locus_status.json','w'),default=str)
if not RUN.get('keep_ld',False):
    for f in os.listdir(LD):
        if f.endswith('.r.tsv') or f.endswith('.r.npy'): os.remove(f'{LD}/{f}')
