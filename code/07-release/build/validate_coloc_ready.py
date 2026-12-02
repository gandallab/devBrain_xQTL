#!/usr/bin/env python3
"""validate_coloc_ready.py <qtl> <panel> - check a 01-coloc-ready table against its 00-original source."""
import sys, os, json, gzip, subprocess, random, numpy as np, pandas as pd
from scipy.stats import norm
q,pan=sys.argv[1],sys.argv[2]
REL='/mnt/isilon/gandal_lab/shared/dev-brain-bulk/wen-science-2024'; W='/scr1/users/gandalm/wen_release'
ENV='/scr1/users/gandalm/envs/pncqc/bin'; TBX=f'{ENV}/tabix'; BCF=f'{ENV}/bcftools'
def sh(c): return subprocess.run(c,shell=True,check=True,capture_output=True,text=True,executable='/bin/bash').stdout
P=pd.read_csv(f'{REL}/02-annotation/panels.tsv',sep='\t'); r=P[(P.qtl_type==q)&(P.panel==pan)].iloc[0]
log=pd.read_csv(f'{W}/coloc_ready/{q}_{pan}/build_log.tsv',sep='\t',header=None,index_col=0)[1].to_dict()
src=f"{REL}/{log['source']}"; T=f'{REL}/01-coloc-ready/{q}_{pan}.GRCh38.tsv.gz'
COLS=['chrom','pos','snp','effect_allele','other_allele','feature_id','gene_symbol','ensg','modality','beta','se','z','p_value','maf','n','dataset','variant_id','rsid','pos_hg19','tss_dist','coloc_usable']
out=dict(qtl=q,panel=pan,rows_in=int(log['rows_in']),rows_out=int(log['rows_out']),rows_no_grch38=int(log['rows_dropped_variant_not_on_GRCh38']))
out['a_rows_balance_ok']=out['rows_in']==out['rows_out']+out['rows_no_grch38']
n_lines=int(sh(f"{ENV}/bgzip -dc {T} | wc -l"))-1; out['a_rows_in_file']=n_lines; out['a_file_rows_ok']=n_lines==out['rows_out']
# (b) random sample of original rows
noslope=(q=='sqtl' and pan in ('female','male')); chunks=src.endswith('chunks.txt.gz')
f=min(1.0,100000/out['rows_in'])
skip='' if chunks else 'NR>1 &&'
raw=sh(f"zcat {src} | awk -v f={f} 'BEGIN{{srand(7)}} {skip} rand()<f'")
sep=' ' if chunks else '\t'
S=pd.read_csv(pd.io.common.StringIO(raw),sep=sep,header=None,dtype=str)
S=S.iloc[:,:3] if noslope else S.iloc[:,:5]; S.columns=['pid','sid','npval'] if noslope else ['pid','sid','dist','npval','slope']
V=pd.read_csv(f'{REL}/02-annotation/variants_{r.genotype_panel}.tsv.gz',sep='\t',dtype={'chr':str},usecols=['sid','chr','pos_hg38','match','effect_allele','other_allele','pos_hg19','ref_hg19','alt_hg19']).rename(columns={'effect_allele':'v_effect_allele','other_allele':'v_other_allele','pos_hg19':'v_pos_hg19'})
S=S.merge(V,on='sid',how='left'); onb=S.match.isin(['same','swapped','lifted_chain'])
out['b_sample_rows']=len(S); out['b_sample_on_grch38']=int(onb.sum())
reg=S[onb][['chr','pos_hg38']].drop_duplicates(); reg['pos_hg38']=reg.pos_hg38.astype(int)
reg.sort_values(['chr','pos_hg38']).to_csv(f'{W}/val_{q}_{pan}.reg',sep='\t',index=False,header=False)
S[onb][['pid','sid']].drop_duplicates().to_csv(f'{W}/val_{q}_{pan}.keys',sep='\t',index=False,header=False)
hits=sh(f"awk -F'\\t' 'NR==FNR{{k[$1\"\\t\"$2];next}} (($6\"\\t\"$17) in k)' {W}/val_{q}_{pan}.keys <({TBX} -R {W}/val_{q}_{pan}.reg {T})")   # keep only sampled pairs
Hh=pd.read_csv(pd.io.common.StringIO(hits),sep='\t',header=None,names=COLS,dtype=str).drop_duplicates(['feature_id','variant_id'])
M=S[onb].merge(Hh,left_on=['pid','sid'],right_on=['feature_id','variant_id'],how='left')
out['b_found']=int(M.feature_id.notna().sum())
mm=M[M.feature_id.notna()]
out['b_p_string_equal']=int((mm.p_value==mm.npval).sum())
if not noslope:
    out['b_beta_string_equal']=int((mm.beta==mm.slope).sum())
    b=mm.slope.astype(float).values; p=mm.npval.astype(float).values; z=np.sign(b)*norm.isf(p/2)
    zt=pd.to_numeric(mm.z,errors='coerce').values; st=pd.to_numeric(mm.se,errors='coerce').values
    ok=np.isfinite(z)&np.isfinite(zt)
    out['c_z_max_rel_err']=float(np.nanmax(np.abs(zt[ok]-z[ok])/np.maximum(1,np.abs(z[ok]))))
    out['c_se_max_rel_err']=float(np.nanmax(np.abs(st[ok]-np.abs(b[ok]/z[ok]))/np.abs(b[ok]/z[ok])))
    out['c_effect_allele_equals_variant_table']=float(((mm.effect_allele==mm.v_effect_allele)&(mm.other_allele==mm.v_other_allele)).mean())
    out['c_effect_allele_is_hg19_alt_on_grch38']=float(((mm.effect_allele==mm.alt_hg19)|(mm.match=='swapped')).mean())
# (d) tabix region vs full scan (only for tables < 20 GB)
if os.path.getsize(T)<20e9:
    rng=random.Random(3); res=[]
    full=None
    for k in range(3):
        row=Hh.sample(1,random_state=k).iloc[0]; cc,pp=row.chrom,int(row.pos); s,e=max(1,pp-100000),pp+100000
        nt=int(sh(f'{TBX} {T} {cc}:{s}-{e} | wc -l'))
        nf=int(sh(f"{ENV}/bgzip -dc {T} | awk -F'\\t' '$1==\"{cc}\" && $2>={s} && $2<={e}' | wc -l"))
        res.append((cc,s,e,nt,nf))
    out['d_tabix_vs_scan']=res; out['d_ok']=all(x[3]==x[4] for x in res)
# (e) effect allele + maf vs this panel's own samples in the hg19 VCF (500 random variants)
vcf={'mixed':'filtered.hg19.sorted.vcf.gz'}.get(r.genotype_panel,f'{r.genotype_panel}/filtered.hg19.sorted.vcf.gz')
vcf='/mnt/isilon/gandal_lab/globus/hoffman2_cindywen/isoform_twas/genotype/all_data/isec_R2_greater_than_3/ancestry/'+vcf
ev=mm[mm.match.isin(['same','lifted_chain'])].drop_duplicates('variant_id').sample(min(500,len(mm)),random_state=1)
ev[['chr','v_pos_hg19']].astype({'v_pos_hg19':int}).sort_values(['chr','v_pos_hg19']).to_csv(f'{W}/val_{q}_{pan}.vreg',sep='\t',index=False,header=False)
vq=sh(f"{BCF} view -R {W}/val_{q}_{pan}.vreg -S {REL}/{r.sample_list} --force-samples {vcf} | {BCF} query -f '%ID\\t%REF\\t%ALT[\\t%GT]\\n'")
af={}
for l in vq.splitlines():
    x=l.split('\t'); g=[a.replace('|','/') for a in x[3:]]; d=[{'0/0':0,'0/1':1,'1/0':1,'1/1':2}.get(a) for a in g]; d=[v for v in d if v is not None]
    af[x[0]]=(x[2],sum(d)/(2*len(d)) if d else np.nan)
ev['vcf_alt']=ev.variant_id.map(lambda s: af.get(s,(None,np.nan))[0]); ev['vcf_af']=ev.variant_id.map(lambda s: af.get(s,(None,np.nan))[1])
ev=ev[ev.vcf_alt.notna()]
out['e_n']=len(ev); out['e_alt_equal_hg19_alt']=float((ev.vcf_alt==ev.alt_hg19).mean())
out['e_maf_max_abs_err']=float(np.nanmax(np.abs(pd.to_numeric(ev.maf,errors='coerce')-np.minimum(ev.vcf_af,1-ev.vcf_af))))
# (f) audit refit pairs (mixed eQTL/isoQTL/sQTL, EUR eQTL)
rf=f'{W}/slope_refit_comparison.tsv'
case={'eqtl_mixed':'eqtl_mixed','isoqtl_mixed':'isoqtl_mixed','sqtl_mixed':'sqtl_mixed','eqtl_eur':'eqtl_eur'}.get(f'{q}_{pan}')
if case and os.path.exists(rf):
    RF=pd.read_csv(rf,sep='\t',dtype={'pid':str,'sid':str}); RF=RF[(RF.case==case)&RF.refit_p_qnorm_with_sex.notna()].rename(columns={'refit_slope_qnorm_with_sex':'slope_qn','refit_p_qnorm_with_sex':'p_qn'}).drop(columns=['chrom','pos'],errors='ignore')
    RF=RF.merge(V[['sid','chr','pos_hg38','match']],on='sid',how='left'); RF=RF[RF.match.isin(['same','lifted_chain','swapped'])]
    rg=RF[['chr','pos_hg38']].drop_duplicates().astype({'pos_hg38':int}).sort_values(['chr','pos_hg38'])
    rg.to_csv(f'{W}/val_{q}_{pan}.rreg',sep='\t',index=False,header=False)
    RF[['pid','sid']].drop_duplicates().to_csv(f'{W}/val_{q}_{pan}.rkeys',sep='\t',index=False,header=False)
    hh=pd.read_csv(pd.io.common.StringIO(sh(f"awk -F'\\t' 'NR==FNR{{k[$1\"\\t\"$2];next}} (($6\"\\t\"$17) in k)' {W}/val_{q}_{pan}.rkeys <({TBX} -R {W}/val_{q}_{pan}.rreg {T})")),sep='\t',header=None,names=COLS,dtype=str).drop_duplicates(['feature_id','variant_id'])
    J=RF.merge(hh,left_on=['pid','sid'],right_on=['feature_id','variant_id'])
    zq=np.sign(J.slope_qn)*norm.isf(J.p_qn/2); zt=J.z.astype(float)
    out['f_refit_pairs']=len(J); out['f_beta_vs_refit_r']=float(np.corrcoef(J.beta.astype(float),J.slope_qn)[0,1])
    out['f_z_vs_refit_r']=float(np.corrcoef(zt,zq)[0,1]); out['f_sign_agree']=float((np.sign(zt)==np.sign(zq)).mean())
json.dump(out,open(f'{W}/coloc_ready/validation_{q}_{pan}.json','w'),indent=1,default=str); print(json.dumps(out,indent=1,default=str))
