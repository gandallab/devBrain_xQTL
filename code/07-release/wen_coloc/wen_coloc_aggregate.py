#!/usr/bin/env python3
"""wen_coloc_aggregate.py - stage 3 of wen_coloc: collect every locus x panel x feature result into one report."""
import sys, os, json, glob, pandas as pd, numpy as np
run=sys.argv[1]; RUN=json.load(open(f'{run}/run_settings.json')); here=os.path.dirname(os.path.abspath(__file__))
CFG=json.load(open(f'{here}/wen_coloc_config.json')); D={**CFG['defaults'],**RUN.get('overrides',{})}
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
    first=['locus','chr','lead_pos','lead_rsid','lead_p','panel','feature_id','gene_symbol','ensg','status','PP.H4.abf','PP.H3.abf','hit1','hit2','p12_pass_range','qtl_min_p_window']
    res=res[[c for c in first if c in res]+[c for c in res if c not in first]]
    res.to_csv(f'{run}/coloc_all.tsv',sep='\t',index=False)
    hits=res[(res.status=='complete')&(res['PP.H4.abf']>=D['h4_threshold'])].sort_values('PP.H4.abf',ascending=False)
    hits.to_csv(f'{run}/coloc_hits.tsv',sep='\t',index=False)
    res[res.status=='review_required'].to_csv(f'{run}/review_required.tsv',sep='\t',index=False)
else: hits=pd.DataFrame()
if len(cov): cov.to_csv(f'{run}/coverage.tsv',sep='\t',index=False)
st.to_csv(f'{run}/loci_status.tsv',sep='\t',index=False)
def cnt(x): return x.value_counts().to_dict() if len(x) else {}
pairs_status=cnt(res.drop_duplicates('pair').status) if len(res) else {}
lines=[f"# wen_coloc run report", "",
 f"GWAS: {RUN['gwas']} ({RUN['build']}, type {RUN['type']}, N {RUN['N']}{', s '+str(RUN['s']) if RUN.get('s') else ''})",
 f"Method: SuSiE-coloc through the pinned hub colocalization runner (commit {CFG['hub_commit'][:12]}); GWAS LD = UKB EUR 20k (GRCh38); QTL LD = in-sample Wen genotypes of each panel's QTL samples.",
 f"Priors p1={D['p1']} p2={D['p2']} p12={D['p12']}; H4 threshold {D['h4_threshold']}; window +-{D['window']} bp around each lead; features with min P < {D['feature_min_p']} in the window and TSS/intron start within {D.get('feature_max_dist',D['window'])} bp of the lead.",
 "", "## Palindromic SNPs (A/T, C/G)",
 (lambda pr: f"- GWAS palindromes in UKB: {pr.get('palindromic_in_ukb',0)}; strand-verified and kept: {pr.get('palindromic_verified',0)}; dropped (MAF >= 0.4): {pr.get('palindromic_maf_too_high',0)}; dropped (frequency discordant with UKB EUR): {pr.get('palindromic_freq_discordant',0)}"+(f"\n- WARNING: {pr['note']}" if pr.get('note') else ''))(json.load(open(f'{run}/prep_report.json')).get('palindromes',{})),
 "", "## Summary",
 f"- Loci: {len(loci)} ({cnt(st.status) if len(st) else {}})",
 f"- Locus x panel x feature pairs tested: {len(res.drop_duplicates('pair')) if len(res) else 0}; status: {pairs_status}",
 f"- Credible-set pairs with PP.H4 >= {D['h4_threshold']}: {len(hits)} ({hits.drop_duplicates(['locus','gene_symbol']).shape[0] if len(hits) else 0} locus-gene combinations)",
 ]
if len(cov):
    lt=cov.groupby('panel').lead_tested_in_panel.mean().round(3)
    lines+=["", "## GWAS lead coverage", "Fraction of loci whose GWAS lead variant is tested in each panel (the rest can only colocalise through an r2 >= 0.8 UKB proxy; with none, the pair is review_required):", ""]
    lines+=[f"- {k}: {v}" for k,v in lt.items()]
lines+=["", "## Status meanings",
 "- complete: posterior computed; read PP.H4 together with PP.H3 and p12_pass_range.",
 "- review_required: an evidence gate stopped the pair before inference (GWAS lead untested with no r2 >= 0.8 proxy retained; QTL lead or >= 5% of QTL ABF mass lost; LD/z inconsistency s > max_s; or allele-switch candidates). Not evidence against colocalisation. See reason, the gwas_* columns and coverage.tsv.\n- complete with gwas_lead_retained = FALSE: the posterior rests on the GWAS proxy in gwas_best_proxy (r2 in gwas_best_proxy_r2); report as proxy-based.",
 "- unresolved: SuSiE found no credible set on one side. Not evidence for distinct variants.",
 "- failed: input or runtime error; see reason.",
 "", "Files: coloc_all.tsv (every pair), coloc_hits.tsv, review_required.tsv, coverage.tsv, loci_status.tsv, loci/<locus>/runs/<pair>/ (hub runner outputs incl. run.json)."]
open(f'{run}/run_report.md','w').write('\n'.join(lines)+'\n'); print('\n'.join(lines))
