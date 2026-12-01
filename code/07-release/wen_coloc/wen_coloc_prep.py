#!/usr/bin/env python3
"""wen_coloc_prep.py - stage 1 of wen_coloc: read any GWAS summary-statistics file, put it on GRCh38, key every
variant to the UKB EUR 20k LD panel, and define loci.

Writes <out>/gwas.GRCh38.tsv.gz, <out>/loci.tsv, <out>/prep_report.json.
Column detection is by common header names (lab shared/GWAS 01-reheadered files, PGC daner, PGC-VCF TSV,
GWAS-SSF, regenie/SAIGE-style). Use --map to override, e.g. --map beta=LOG_OR,se=SE_LOGOR.
"""
import argparse, gzip, json, os, re, sys, bisect, numpy as np, pandas as pd
CFG=json.load(open(os.environ.get('WEN_COLOC_CONFIG') or os.path.join(os.path.dirname(os.path.abspath(__file__)),'wen_coloc_config.json')))
ap=argparse.ArgumentParser()
ap.add_argument('--gwas',required=True); ap.add_argument('--out',required=True)
ap.add_argument('--build',required=True,choices=['GRCh37','GRCh38'])
ap.add_argument('--type',required=True,choices=['cc','quant']); ap.add_argument('--s',type=float); ap.add_argument('--N',type=float)
ap.add_argument('--sdY',type=float); ap.add_argument('--map',default='')
ap.add_argument('--loci'); ap.add_argument('--lead-p',type=float,default=5e-8); ap.add_argument('--window',type=int,default=500000)
ap.add_argument('--min-info',type=float,default=0.7); ap.add_argument('--min-maf',type=float,default=0.01)
a=ap.parse_args(); os.makedirs(a.out,exist_ok=True); rep=dict(args=vars(a))
ALIASES={
 'snp':['snp','rsid','rs','markername','variant_id','id','snpid','rs_id','marker'],
 'chr':['chr','chrom','chromosome','#chrom','#chr','chr_name','hg19chrc','chrom_b38'],
 'pos':['bp','pos','position','base_pair_location','bp_hg19','pos_b38','genpos','basepair'],
 'ea':['a1','ea','effect_allele','alt','allele1','tested_allele','effectallele','a1_effect'],
 'oa':['a2','oa','nea','other_allele','ref','allele0','a0','allele2','non_effect_allele','otherallele','a2_other'],
 'beta':['beta','b','effect','logor','log_or','es','effect_size','beta_hat'],
 'or':['or','odds_ratio'],
 'se':['se','stderr','standard_error','se_beta','sebeta','se_logor'],
 'z':['z','zscore','z_score','zstat','stat'],
 'p':['p','pval','p_value','pvalue','p-value','p.value','p_bolt_lmm','p_bolt_lmm_inf','log10p'],
 'eaf':['eaf','freq','frq','af','a1freq','effect_allele_frequency','freq1','af_alt','a1_freq'],
 'maf':['maf','minor_allele_frequency'],   # used only for the --min-maf filter, never for palindrome strand checks
 'info':['info','imputation','impinfo','r2','minimac_r2','rsq'],
 'n':['n','neff','n_total','sample_size','nobs','totaln','n_eff','neff_half']}
def read_any(path):
    is_gz=open(path,'rb').read(2)==b'\x1f\x8b'          # gzip/bgzip by magic bytes, whatever the file name
    op=gzip.open if is_gz else open
    with op(path,'rt') as fh:
        skip=0
        for l in fh:
            if l.startswith('##'): skip+=1; continue
            hdr=l; break
    sep='\t' if '\t' in hdr else (',' if hdr.count(',')>hdr.count(' ') else r'\s+')
    return pd.read_csv(path,sep=sep,skiprows=skip,dtype=str,compression='gzip' if is_gz else None,engine='c' if sep!=r'\s+' else 'python')
d=read_any(a.gwas); rep['rows_in']=len(d)
low={c.lower().lstrip('#'):c for c in d.columns}
col={}
for k,al in ALIASES.items():
    for x in al:
        if x.lstrip('#') in low: col[k]=low[x.lstrip('#')]; break
# daner: FRQ_A_xxx / FRQ_U_xxx, Nca/Nco
fa=[c for c in d.columns if c.upper().startswith('FRQ_A_')]; fu=[c for c in d.columns if c.upper().startswith('FRQ_U_')]
if fa and fu and 'eaf' not in col: col['eaf_a'],col['eaf_u']=fa[0],fu[0]
for kv in filter(None,a.map.split(',')):
    k,v=kv.split('='); col[k.strip()]=v.strip()
rep['columns']=col
need=['chr','pos','ea','oa']
miss=[k for k in need if k not in col]
if miss: sys.exit(f'Could not find columns {miss}; pass --map, e.g. --map chr=CHR,pos=BP. Columns seen: {list(d.columns)}')
g=pd.DataFrame({'chr':d[col['chr']].str.replace('^chr','',regex=True,case=False),'pos':pd.to_numeric(d[col['pos']],errors='coerce'),
                'ea':d[col['ea']].str.upper(),'oa':d[col['oa']].str.upper()})
g['rsid']=d[col['snp']] if 'snp' in col else ''
if 'beta' in col: g['beta']=pd.to_numeric(d[col['beta']],errors='coerce')
elif 'or' in col: g['beta']=np.log(pd.to_numeric(d[col['or']],errors='coerce')); rep['effect_from']='log(OR)'
if 'se' in col: g['se']=pd.to_numeric(d[col['se']],errors='coerce')
pcol=col.get('p'); p=pd.to_numeric(d[pcol],errors='coerce') if pcol else None
if pcol and 'log' in pcol.lower():
    # log-scale P column: -log10(P) (positive) or log10(P) (negative); decide from the sign of the values, not the name
    neg=bool(np.nanmedian(p.values)<0); p=10**p if neg else 10**(-p); rep['p_from']='log10(P)' if neg else '-log10(P)'
if 'se' not in g:
    if 'z' in col and 'beta' in g: g['se']=g.beta/pd.to_numeric(d[col['z']],errors='coerce')
    elif p is not None and 'beta' in g:
        # P of 0 (float underflow) would give se = 0 and silently drop the strongest SNPs: clamp at 1e-300 and count
        from scipy.stats import norm; pc_=p.clip(lower=1e-300); rep['p_clamped_1e-300']=int((p<1e-300).sum())
        g['se']=np.abs(g.beta/norm.isf(pc_/2)); rep['se_from']='beta and P'
    else: sys.exit('Need SE, or Z, or P together with BETA/OR')
g['se']=g.se.abs(); g['p']=p if p is not None else np.nan
if 'eaf' in col: g['eaf']=pd.to_numeric(d[col['eaf']],errors='coerce')
elif 'eaf_a' in col:
    nca=pd.to_numeric(d.get('Nca'),errors='coerce'); nco=pd.to_numeric(d.get('Nco'),errors='coerce')
    fa_=pd.to_numeric(d[col['eaf_a']],errors='coerce'); fu_=pd.to_numeric(d[col['eaf_u']],errors='coerce')
    g['eaf']=np.where(nca.notna()&nco.notna(),(fa_*nca+fu_*nco)/(nca+nco),fu_); rep['eaf_from']='daner pooled FRQ_A/FRQ_U'
if 'info' in col: g['info']=pd.to_numeric(d[col['info']],errors='coerce')
n0=len(g)
g=g[g.chr.isin([str(i) for i in range(1,23)])&g.pos.notna()&g.beta.notna()&g.se.notna()&(g.se>0)&np.isfinite(g.beta)]
g=g[g.ea.str.fullmatch('[ACGT]+')&g.oa.str.fullmatch('[ACGT]+')&(g.ea!=g.oa)]
rep['rows_valid_autosomal']=len(g); rep['rows_dropped_invalid']=n0-len(g)
if 'info' in g and g['info'].notna().any(): k0=len(g); g=g[~(g['info']<a.min_info)]; rep['rows_dropped_info']=k0-len(g)
g['pos']=g.pos.astype(int)
# --- GRCh37 -> GRCh38 liftover (chain, + strand blocks only; minus-strand blocks dropped and counted) ---
if a.build=='GRCh37':
    blocks={}
    with gzip.open(CFG['chain_GRCh37_to_GRCh38'],'rt') as fch:
        cur=None
        for l in fch:
            x=l.split()
            if not x: continue
            if x[0]=='chain': cur=[x[2],int(x[5]),x[7],x[9],int(x[10]),int(x[8])]; continue
            size=int(x[0]); tn,ts,qn,qstr,qs,qsize=cur; blocks.setdefault(tn,[]).append((ts,ts+size,qn,qstr,qs,qsize))
            if len(x)==3: cur[1]=ts+size+int(x[1]); cur[4]=qs+size+int(x[2])
    for k_ in blocks: blocks[k_].sort()
    st={k_:[b[0] for b in v] for k_,v in blocks.items()}
    def lift(c,p_):
        v=blocks.get(c); i=bisect.bisect_right(st[c],p_-1)-1 if v else -1
        if i<0: return (None,None)
        ts,te,qn,qstr,qs,qsize=v[i]
        if not (ts<=p_-1<te) or qstr!='+' : return (None,None)
        return (qn,qs+(p_-1-ts)+1)
    L=[lift(c,p_) for c,p_ in zip(g.chr,g.pos)]
    g['chr38']=[x[0] for x in L]; g['pos38']=[x[1] for x in L]
    ok=g.chr38.notna()&(g.chr38==g.chr); rep['rows_lifted']=int(ok.sum()); rep['rows_lift_failed']=int((~ok).sum())
    g=g[ok].copy(); g['pos_hg19']=g.pos; g['pos']=g.pos38.astype(int)
    g=g.drop(columns=['chr38','pos38'])
g['key']=g.chr+':'+g.pos.astype(str)+':'+np.minimum(g.ea,g.oa)+':'+np.maximum(g.ea,g.oa)
k0=len(g); g=g.sort_values('se').drop_duplicates('key'); rep['rows_dropped_duplicate_variant']=k0-len(g)
# key to UKB EUR 20k LD panel (alleles as a set, so either orientation matches)
ukb=pd.read_csv(CFG['ukb_ld_pfile']+'.pvar',sep='\t',comment='#',header=None,names=['uchr','upos','uid','uref','ualt'],dtype={'uchr':str})
ukb['uchr']=ukb.uchr.str.replace('chr','',regex=False)
ukb['key']=ukb.uchr+':'+ukb.upos.astype(str)+':'+np.minimum(ukb.uref,ukb.ualt)+':'+np.maximum(ukb.uref,ukb.ualt)
ukb=ukb.drop_duplicates('key',keep=False); ukb=ukb[~ukb.uid.duplicated(keep=False)]
g=g.merge(ukb[['key','uid','uref','ualt']],on='key',how='left'); g['in_ukb']=g.uid.notna()
rep['rows_in_ukb_ld']=int(g.in_ukb.sum())
if 'eaf' in g: g['maf']=np.minimum(g.eaf,1-g.eaf)
elif 'maf' in col:
    mf=pd.to_numeric(d.loc[g.index,col['maf']],errors='coerce'); g['maf']=np.minimum(mf,1-mf); rep['maf_from']=col['maf']
# --- strand verification of palindromic (A/T, C/G) SNPs against UKB EUR allele frequencies ---
# kept only if MAF_UKB < max_palindrome_maf and |GWAS EAF - UKB frequency of the same allele| < max_palindrome_af_diff
PAL={'AT','TA','CG','GC'}; g['palindromic']=(g.ea+g.oa).isin(PAL); g['pal_verified']=False
pr=dict(palindromic_in_ukb=int((g.palindromic&g.in_ukb).sum()))
def verify_palindromes(ea,eaf,fq_alt,af_alt):
    """Strand check for A/T and C/G SNPs. Keep one only if the GWAS effect-allele frequency (never MAF, which names no allele)
    is within max_palindrome_af_diff of the UKB EUR frequency of the same allele AND at least min_palindrome_flip_gap away from
    the strand-flipped frequency, with UKB MAF < max_palindrome_maf. A frequency that cannot tell the two strands apart is rejected."""
    eaf=np.asarray(eaf,float); af_alt=np.asarray(af_alt,float)
    af_ea=np.where(np.asarray(ea)==np.asarray(fq_alt),af_alt,1-af_alt); maf_u=np.minimum(af_alt,1-af_alt)
    d_same=np.abs(eaf-af_ea); d_flip=np.abs(eaf-(1-af_ea))
    ok=(np.isfinite(eaf)&np.isfinite(af_ea)&(maf_u<CFG['max_palindrome_maf'])&(d_same<CFG['max_palindrome_af_diff'])
        &(d_flip>=CFG.get('min_palindrome_flip_gap',0.2)))
    return ok,maf_u
if 'eaf' in g and g['eaf'].notna().any() and CFG.get('ukb_afreq') and os.path.exists(CFG['ukb_afreq']):
    fq=pd.read_csv(CFG['ukb_afreq'],sep='\t',usecols=['ID','ALT','ALT_FREQS']).rename(columns={'ID':'uid','ALT':'fq_alt','ALT_FREQS':'af_alt'})
    assert not fq.uid.duplicated().any(), 'ukb_afreq has duplicate IDs; it must match ukb_ld_pfile one row per variant'
    pm=g.palindromic&g.in_ukb; sub=g.loc[pm,['uid','ea','eaf']].merge(fq,on='uid',how='left',validate='many_to_one')
    assert len(sub)==int(pm.sum())
    ok,maf_u=verify_palindromes(sub.ea.values,sub.eaf.values,sub.fq_alt.values,sub.af_alt.values)
    g.loc[pm,'pal_verified']=ok
    hasf=np.isfinite(sub.eaf.values.astype(float))&np.isfinite(sub.af_alt.values.astype(float))
    pr.update(palindromic_verified=int(ok.sum()),palindromic_maf_too_high=int((hasf&(maf_u>=CFG['max_palindrome_maf'])).sum()),
              palindromic_freq_discordant=int((hasf&(maf_u<CFG['max_palindrome_maf'])&~ok).sum()),
              palindromic_no_frequency=int((~hasf).sum()))
else:
    pr['palindromic_verified']=0
    pr['note']=('the GWAS gives MAF but no effect-allele frequency; MAF cannot verify palindrome strand, so all palindromic SNPs are dropped by the runner'
                if 'maf' in col and 'eaf' not in g else
                'no GWAS effect-allele frequency (or no UKB frequency file): all palindromic SNPs are dropped by the runner')
rep['palindromes']=pr
k0=len(g)
if 'maf' in g and g['maf'].notna().any(): g=g[~(g['maf']<a.min_maf)]
rep['rows_dropped_maf']=k0-len(g)
g=g.sort_values(['chr','pos'],key=lambda s: s.astype(int) if s.name=='chr' else s)
g.to_csv(os.path.join(a.out,'gwas.GRCh38.tsv.gz'),sep='\t',index=False)
# --- loci: greedy clumping of P < lead_p leads by distance; MHC / chr8 inversion excluded ---
EXCL=[tuple(x) for x in CFG['excluded_regions_GRCh38']]
def excluded(c,p_): return any(c==ec and es<=p_<=ee for ec,es,ee in EXCL)
if a.loci:
    loci=pd.read_csv(a.loci,sep='\t',dtype={'chr':str}); loci['chr']=loci.chr.str.replace('^chr','',regex=True)
    if 'locus' not in loci: loci['locus']=['L%03d'%(i+1) for i in range(len(loci))]
    # lead = min-P GWAS variant in the window (or at lead_pos when given); never the window midpoint
    pv=g['p'].where(g['p'].notna(),2*__import__('scipy.stats',fromlist=['norm']).norm.sf(np.abs(g.beta/g.se)))   # per-row fill
    gg=g.assign(pp=pv); rows=[]
    for r in loci.itertuples():
        w=gg[(gg.chr==r.chr)&(gg.pos>=r.start)&(gg.pos<=r.end)]
        if 'lead_pos' in loci and pd.notna(getattr(r,'lead_pos',np.nan)): w=w[w.pos==int(r.lead_pos)]
        if not len(w): rows.append(dict(lead_pos=np.nan,lead_key=None,lead_rsid=None,lead_p=np.nan,lead_in_ukb=False)); continue
        b=w.sort_values('pp').iloc[0]
        rows.append(dict(lead_pos=int(b.pos),lead_key=b.key,lead_rsid=b.get('rsid'),lead_p=b.pp,lead_in_ukb=bool(b.in_ukb)))
    loci=pd.concat([loci.drop(columns=[c for c in ['lead_pos'] if c in loci]).reset_index(drop=True),pd.DataFrame(rows)],axis=1)
    rep['user_loci_without_gwas_variants']=int(loci.lead_key.isna().sum()); loci=loci[loci.lead_key.notna()]
    loci['lead_pos']=loci.lead_pos.astype(int); loci['sig_start']=loci.lead_pos; loci['sig_end']=loci.lead_pos
else:
    # Automatic loci (v1.1). Significant SNPs (P < lead_p, outside excluded regions) are clustered when their +-window
    # intervals touch; each locus spans [first significant SNP - window, last + window], so every significant SNP has a
    # full window of flank inside a tested locus. A locus with more than max_locus_snps UKB-matched GWAS SNPs is split at
    # its largest gap between significant SNPs (pieces may overlap). v1.0 tested only lead +- window and suppressed other
    # leads within 2 x window, which left signals 0.5-1 Mb from a stronger lead in no window.
    pv=g['p'].where(g['p'].notna(),2*__import__('scipy.stats',fromlist=['norm']).norm.sf(np.abs(g.beta/g.se)))   # per-row fill
    sig=g.assign(pp=pv)[lambda x: x.pp<a.lead_p]
    sig=sig[[not excluded(c,p_) for c,p_ in zip(sig.chr,sig.pos)]].sort_values(['chr','pos'])
    maxs=int(CFG['defaults'].get('max_locus_snps',6000))
    upos={c_:np.sort(v.values) for c_,v in g[g.in_ukb].groupby('chr').pos}
    def nsnp(c_,s_,e_):
        v=upos.get(c_,np.array([])); return int(np.searchsorted(v,e_,'right')-np.searchsorted(v,s_,'left'))
    min_gap=int(CFG['defaults'].get('min_split_gap',100000)); hard=int(CFG['defaults'].get('max_ld_snps',10000))
    def split(c_,d):
        # left-to-right sweep: grow a locus while its window stays <= max_locus_snps, then cut at the last gap between significant
        # SNPs that is >= min_split_gap. Without such a gap the locus keeps growing (dense clusters, e.g. CSMD1 on chr8) up to the
        # runner's hard limit max_ld_snps. Every significant SNP keeps a full window of flank inside its locus.
        p=d.pos.values.astype(int); n=len(p); out=[]; i=0
        win=lambda i_,j_: nsnp(c_,max(1,p[i_]-a.window),p[j_]+a.window)
        while i<n:
            j=i
            while j+1<n and win(i,j+1)<=maxs: j+=1
            if j+1<n and p[j+1]-p[j]<min_gap:
                ks=[k for k in range(i,j) if p[k+1]-p[k]>=min_gap]
                if ks: j=ks[-1]
                else:
                    while j+1<n and p[j+1]-p[j]<min_gap and win(i,j+1)<=hard: j+=1
            out.append(d.iloc[i:j+1]); i=j+1
        return out
    pieces=[]
    for c_,d in sig.groupby('chr',sort=False):
        brk=np.r_[0,np.where(np.diff(d.pos.values)>2*a.window)[0]+1,len(d)]
        for i in range(len(brk)-1): pieces+=[(c_,x) for x in split(c_,d.iloc[brk[i]:brk[i+1]])]
    rows=[]
    for c_,d in pieces:
        b=d.sort_values('pp').iloc[0]
        rows.append(dict(chr=c_,lead_pos=int(b.pos),start=max(1,int(d.pos.min())-a.window),end=int(d.pos.max())+a.window,
                         sig_start=int(d.pos.min()),sig_end=int(d.pos.max()),n_sig_snps=len(d),
                         lead_key=b.key,lead_rsid=b.rsid,lead_p=b.pp,lead_in_ukb=bool(b.in_ukb)))
    loci=pd.DataFrame(rows)
    if len(loci):
        loci=loci.sort_values(['chr','start'],key=lambda x: x.astype(int)).reset_index(drop=True)
        loci.insert(0,'locus',['L%03d'%(i+1) for i in range(len(loci))])
        ov=[]
        for r in loci.itertuples():
            o=loci[(loci.chr==r.chr)&(loci.locus!=r.locus)&(loci.start<=r.end)&(loci.end>=r.start)].locus
            ov.append(','.join(o))
        loci['overlaps_loci']=ov
    rep['n_sig_snps_outside_excluded']=len(sig)
if len(loci):
    gu=g[g.in_ukb]; loci['n_gwas_snps_ukb']=[int(((gu.chr==str(r.chr))&(gu.pos>=r.start)&(gu.pos<=r.end)).sum()) for r in loci.itertuples()]
    loci=loci[['locus']+[c for c in loci if c!='locus']]   # locus id must be column 1 (array tasks read it)
rep['excluded_regions_GRCh38']=EXCL; rep['n_loci']=len(loci)
if len(loci) and 'n_sig_snps' in loci: rep['locus_rule']='v1.1 span of significant SNPs +- window; split above max_locus_snps'
loci.to_csv(os.path.join(a.out,'loci.tsv'),sep='\t',index=False)
json.dump(rep,open(os.path.join(a.out,'prep_report.json'),'w'),indent=1,default=str); print(json.dumps(rep,indent=1,default=str))
