#!/usr/bin/env python3
"""wen_coloc_aggregate.py - stage 3 of wen_coloc: collect every locus x panel x feature result into one report."""
import sys, os, json, glob, pandas as pd, numpy as np
run=sys.argv[1]; RUN=json.load(open(f'{run}/run_settings.json')); here=os.path.dirname(os.path.abspath(__file__))
CFG=json.load(open(os.environ.get('WEN_COLOC_CONFIG') or f'{here}/wen_coloc_config.json')); D={**CFG['defaults'],**RUN.get('overrides',{})}
loci=pd.read_csv(f'{run}/loci.tsv',sep='\t',dtype={'chr':str})
R=[];C=[];S=[]
for lid in loci.locus.astype(str):   # locus ids come from loci.tsv (user loci may have any name)
    d=f'{run}/loci/{lid}'
    if os.path.exists(f'{d}/locus_status.json'): S.append(json.load(open(f'{d}/locus_status.json')))
    else: S.append(dict(locus=lid,status='not_finished'))
    if os.path.exists(f'{d}/coverage.tsv'): C.append(pd.read_csv(f'{d}/coverage.tsv',sep='\t'))
    if os.path.exists(f'{d}/results.tsv') and os.path.exists(f'{d}/pairs.tsv'):
        r=pd.read_csv(f'{d}/results.tsv',sep='\t'); p=pd.read_csv(f'{d}/pairs.tsv',sep='\t')
        R.append(p.drop(columns=['config','out']).merge(r,on='pair',how='right').assign(locus=lid))
st=pd.DataFrame(S); cov=pd.concat(C) if C else pd.DataFrame(); res=pd.concat(R) if R else pd.DataFrame()
if len(res):
    for c in ['nsnps','hit1','hit2','idx1','idx2','PP.H0.abf','PP.H1.abf','PP.H2.abf','PP.H3.abf','PP.H4.abf','p12_pass_range']:
        if c not in res: res[c]=np.nan   # fixed schema even when no pair reached inference
    res=res.merge(loci[['locus','chr','lead_pos']+[c for c in ['lead_rsid','lead_p'] if c in loci]],on='locus',how='left')
    # the 39 v1.1 columns keep their positions (positional readers); columns added in v1.2 follow in a fixed order
    v11=['locus','chr','lead_pos','lead_rsid','lead_p','panel','feature_id','gene_symbol','ensg','status','PP.H4.abf','PP.H3.abf','hit1','hit2',
         'hits_r2_ukb','p12_pass_range','qtl_min_p_window','pair','reason','retained','s_gwas','s_qtl','n_cs_gwas','n_cs_qtl','gwas_lead_retained',
         'qtl_lead_retained','gwas_gate','gwas_best_proxy','gwas_best_proxy_r2','gwas_abf_mass_retained','qtl_abf_mass_retained',
         'verified_palindromes_kept','seconds','nsnps','idx1','idx2','PP.H0.abf','PP.H1.abf','PP.H2.abf']
    v12=['hits_r2_qtl_panel','low_cs_lead_r2','gwas_locus_lead_in_span','gwas_region_lead_in_ukb','qtl_lead_shared','gwas_region_lead',
         'qtl_lead_variant','region_start','region_end','qtl_variants_pair','qtl_variants_pair_shared','fraction_gwas','fraction_qtl',
         'qtl_gate','qtl_best_proxy','qtl_best_proxy_r2']
    order=[c for c in v11+v12 if c in res]
    res=res[order+[c for c in res if c not in order]]
    res.to_csv(f'{run}/coloc_all.tsv',sep='\t',index=False)
    hits=res[(res.status=='complete')&(res['PP.H4.abf']>=D['h4_threshold'])].sort_values('PP.H4.abf',ascending=False)
    hits.to_csv(f'{run}/coloc_hits.tsv',sep='\t',index=False)
    res[res.status=='review_required'].to_csv(f'{run}/review_required.tsv',sep='\t',index=False)
    if len(hits):   # one row per locus x gene with a hit; overlapping loci (v1.1 split loci) can repeat a gene
        ov=dict(zip(loci.locus,loci['overlaps_loci'])) if 'overlaps_loci' in loci else {}
        # features without a gene annotation (some LeafCutter introns) are kept, labelled by their feature ID
        hg=hits.assign(gene_symbol=hits.gene_symbol.where(hits.gene_symbol.notna(),hits.feature_id))
        agg=dict(chr=('chr','first'),lead_rsid=('lead_rsid','first'),lead_p=('lead_p','first'),
            panels=('panel',lambda x: ','.join(sorted(set(x)))),max_PP_H4=('PP.H4.abf','max'),
            proxy_only=('gwas_lead_retained',lambda x: not x.astype(str).str.upper().eq('TRUE').any()))
        if 'qtl_lead_retained' in hg: agg['qtl_proxy_only']=('qtl_lead_retained',lambda x: not x.astype(str).str.upper().eq('TRUE').any())
        if 'hits_r2_ukb' in hg: agg['max_hits_r2_ukb']=('hits_r2_ukb','max')
        if 'hits_r2_qtl_panel' in hg: agg['max_hits_r2_qtl_panel']=('hits_r2_qtl_panel','max')
        if 'low_cs_lead_r2' in hg: agg['all_low_cs_lead_r2']=('low_cs_lead_r2',lambda x: x.astype(str).str.upper().eq('TRUE').all())
        if 'gwas_locus_lead_in_span' in hg: agg['locus_lead_outside_span']=('gwas_locus_lead_in_span',lambda x: not x.astype(str).str.upper().eq('TRUE').any())
        gs=hg.groupby(['locus','gene_symbol'],dropna=False).agg(**agg).reset_index()
        gs['overlaps_loci']=gs.locus.map(ov).fillna('')
        gs.sort_values(['locus','max_PP_H4'],ascending=[True,False]).to_csv(f'{run}/coloc_hits_by_gene.tsv',sep='\t',index=False)
else: hits=pd.DataFrame()
if len(cov): cov.to_csv(f'{run}/coverage.tsv',sep='\t',index=False)
st.to_csv(f'{run}/loci_status.tsv',sep='\t',index=False)
def cnt(x): return x.value_counts().to_dict() if len(x) else {}
pairs_status=cnt(res.drop_duplicates(['locus','pair']).status) if len(res) else {}
lines=[f"# wen_coloc run report", "",
 "**Historical workflow for Release 2.1.** Its splicing panels retain two reversed labels. "
 "The GWAS genome build does not switch this workflow to the corrected Release 3.1 panels.", "",
 f"GWAS: {RUN['gwas']} ({RUN['build']}, type {RUN['type']}, N {RUN['N']}{', s '+str(RUN['s']) if RUN.get('s') else ''})",
 f"Method: SuSiE-coloc through the pinned hub colocalization runner (commit {CFG['hub_commit'][:12]}, opt-in patches in hub_colocalization/PATCHES.md); GWAS LD = UKB EUR 20k (GRCh38); QTL LD = in-sample Wen genotypes of each panel's QTL samples (mean-imputed r). wen_coloc {CFG.get('version','')}: each QTL trait table holds every coloc-usable tested variant of the feature; evidence gates: GWAS side lead or UKB r2 >= {D.get('gwas_proxy_r2','-')} proxy retained, QTL side lead or panel-LD r2 >= {D.get('qtl_proxy_r2','-')} proxy retained (otherwise review_required); the variant-overlap minimum ({D['min_overlap']}) applies to {', '.join(D.get('min_overlap_traits',['trait1','trait2']))}.",
 f"Priors p1={D['p1']} p2={D['p2']} p12={D['p12']}; H4 threshold {D['h4_threshold']}; loci = all P < {D['lead_p']} GWAS SNPs grouped when within {2*D['window']} bp, window = first to last significant SNP +-{D['window']} bp (split above {D.get('max_locus_snps','-')} SNPs); each pair is restricted to the window part covered by the feature's cis SNPs; features with min P < {D['feature_min_p']} in the window and TSS/intron start within {D.get('feature_max_dist',D['window'])} bp of a significant SNP.",
 "", "## Palindromic SNPs (A/T, C/G)",
 (lambda pr: f"- GWAS palindromes in UKB: {pr.get('palindromic_in_ukb',0)}; strand-verified and kept: {pr.get('palindromic_verified',0)}; dropped (MAF >= 0.4): {pr.get('palindromic_maf_too_high',0)}; dropped (frequency discordant with UKB EUR): {pr.get('palindromic_freq_discordant',0)}"+(f"\n- WARNING: {pr['note']}" if pr.get('note') else ''))(json.load(open(f'{run}/prep_report.json')).get('palindromes',{})),
 "", "## Summary",
 f"- Loci: {len(loci)} ({cnt(st.status) if len(st) else {}})",
 f"- Locus x panel x feature pairs tested: {len(res.drop_duplicates(['locus','pair'])) if len(res) else 0}; status: {pairs_status}",
 f"- Credible-set pairs with PP.H4 >= {D['h4_threshold']}: {len(hits)} ({hits.assign(g=hits.gene_symbol.fillna(hits.feature_id)).drop_duplicates(['locus','g']).shape[0] if len(hits) else 0} locus-gene combinations)",
 ]
if len(hits):
    flag=lambda col: int(hits[col].astype(str).str.upper().eq('TRUE').sum()) if col in hits else 0
    nflag=lambda col: int(hits[col].astype(str).str.upper().eq('FALSE').sum()) if col in hits else 0
    lines+=[f"- Of these: credible-set leads weakly linked (r2 < 0.5 in UKB EUR or in the QTL panel; low_cs_lead_r2): {flag('low_cs_lead_r2')}; "
            f"locus GWAS lead outside the pair's span (gwas_locus_lead_in_span = FALSE): {nflag('gwas_locus_lead_in_span')}; "
            f"regional GWAS lead absent from UKB EUR 20k (gwas_region_lead_in_ukb = FALSE): {nflag('gwas_region_lead_in_ukb')}; "
            f"resting on a GWAS proxy (gwas_lead_retained = FALSE): {nflag('gwas_lead_retained')}; on a QTL proxy (qtl_lead_retained = FALSE): {nflag('qtl_lead_retained')}"]
if len(cov):
    lt=cov.groupby('panel').lead_tested_in_panel.mean().round(3)
    lines+=["", "## GWAS lead coverage", "Fraction of loci whose GWAS lead variant is tested in each panel (the rest can only colocalise through an r2 >= 0.8 UKB proxy; with none, the pair is review_required):", ""]
    lines+=[f"- {k}: {v}" for k,v in lt.items()]
lines+=["", "## Status meanings",
 "- complete: posterior computed; read PP.H4 together with PP.H3 and p12_pass_range.",
 "- review_required: an evidence gate stopped the pair before inference (GWAS lead untested with no UKB r2 >= 0.8 proxy retained; QTL lead absent from the GWAS/UKB set with no panel-LD r2 >= 0.8 proxy retained; LD/z inconsistency s > max_s; or allele-switch candidates). Not evidence against colocalisation. See reason, the gwas_* columns and coverage.tsv.\n- complete with gwas_lead_retained = FALSE (or qtl_lead_retained = FALSE): the posterior rests on a proxy in gwas_best_proxy / qtl_best_proxy (r2 in gwas_best_proxy_r2 / qtl_best_proxy_r2); report as proxy-based.",
 "- unresolved: SuSiE found no credible set on one side. Not evidence for distinct variants.",
 "- failed: input or runtime error; see reason.",
 "", "Files: coloc_all.tsv (every pair), coloc_hits.tsv, coloc_hits_by_gene.tsv, review_required.tsv, coverage.tsv, loci_status.tsv, loci/<locus>/runs/<pair>/ (hub runner outputs incl. run.json)."]
open(f'{run}/run_report.md','w').write('\n'.join(lines)+'\n'); print('\n'.join(lines))
