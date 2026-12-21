"""Rebuild 3.1 metadata, validating all changed statistics against the release sources."""
import csv, json, os, sys, hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from stage import P,R,C,S,sha,need,checksums,check_pins,hashes

CAT=P/'MANIFEST/release_catalog.tsv'
AUDIT=R/'docs/validation/table_audit.tsv'
EXTRA={CAT:'83aa735af7fe0f8693f18a6774a38d3331bb4d98e1f334a59f00d4301e2f2cb2',
       AUDIT:'a92b580b6c909d8928d19d8bad6a46515184c6aa0818e9eca2cba2d64d4b3b29'}
def rows(path):
    with path.open() as f: return list(csv.DictReader(f,delimiter='\t'))

def put(path,data):
    with path.open('x') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(data)

def read(path,cols=None):
    return pd.read_table(path,usecols=cols,keep_default_na=False,float_precision='round_trip')

def historical(panel):
    name=panel.split('_')[1]
    sex=name in {'female','male'}
    paths=[x for x in rows(CAT) if x['qtl']=='sqtl' and x['panel']==name and x['result_kind']=='perm'
           and (('permutation-results' in x['release_path']) if sex else x['release_path'].endswith('/sig_pheno.txt'))]
    need(len(paths)==1,panel+' original table')
    info=paths[0]
    fn=P/info['release_path']
    need(fn.resolve().is_relative_to(P/'00-original/sqtl') and hashes(fn)['md5']==info['md5'],panel+' original hash')
    feature,q=('phenotype_id','fdr') if sex else ('pid','qval')
    h=read(fn,[feature,q])
    return set(h.loc[h[q]<0.05,feature].astype(str)), info['md5']

def comparison(features,hist):
    shared=features.index.intersection(list(hist))
    x=features.loc[shared]
    both=int(x.qval.lt(.05).sum())
    return dict(sig_features_q05_2020=len(hist),sig2020_tested_in_r3=len(x),sig2020_also_sig_r3=both,
                replication_of_2020=round(both/len(x),4),pi1_r3_among_sig2020=round(1-min(1.,float((x.pval_beta>.5).mean())/.5),4))

def results(base,p):
    prefix=base/'04-qtl-results'/p
    def load(ext,cols=None):
        return read(prefix/(p+'.'+ext+'.tsv.gz'),cols)
    f=load('feature.cis_perm',['phenotype_id','variant_id','slope','num_var','qval','pval_beta','pval_nominal','pval_nominal_threshold','pval_true_df','start_distance']).set_index('phenotype_id')
    need(f.index.is_unique and f.qval.between(0,1).all() and f.pval_beta.between(0,1).all(),p+' feature')
    sig=set(f.index[f.qval<0.05])
    ind=load('cis_independent_qtl',['phenotype_id','rank'])
    need(set(ind.phenotype_id)==sig and not ind.duplicated().any(),p+' conditional')
    su=load('susie_cs',['phenotype_id','variant_id','cs_id','cs_size','min_abs_corr','pip','cs_min_r2'])
    g=su.groupby(['phenotype_id','cs_id'])
    cs=g[['cs_size','cs_min_r2']].first()
    need(set(su.phenotype_id)<=sig and su.min_abs_corr.ge(.5).all() and su.pip.between(0,1).all()
         and not su.duplicated(['phenotype_id','cs_id','variant_id']).any() and (g.size()==cs.cs_size).all()
         and g.pip.sum().ge(.949).all() and (su.cs_min_r2-su.min_abs_corr**2).abs().max()<.002,p+' credible sets')
    d=dict(features_tested=len(f),sig_features_q05=len(sig),conditional_signals=len(ind),
           susie_cs=len(cs),susie_features=su.phenotype_id.nunique(),**{'susie_cs_min_r2_lt_0.5':int((cs.cs_min_r2<.5).sum())},
           susie_median_cs_size=float(cs.cs_size.median()),coloc_ready_rows=int(f.num_var.sum()))
    if not p.startswith('eqtl_'):
        groups=load('group.cis_perm',['group_id','qval','pval_nominal','pval_true_df','pval_nominal_threshold']).set_index('group_id')
        need(groups.index.is_unique and groups.qval.between(0,1).all(),p+' groups')
        d['sig_genes_q05_grouped']=float(groups.qval.lt(.05).sum())
    if p in S:
        for key,t in [('feature',f),('group',groups)]:
            cuts=read(base/'thresholds'/f'{p}.{key}.cutoffs.tsv.gz').set_index(t.index.name)
            need(cuts.index.is_unique and set(cuts.index)==set(t.index) and
                 ((t.pval_nominal<cuts.loc[t.index,'nominal_p_cutoff'])==(t.qval<.05)).all() and
                 ((t.pval_true_df<t.pval_nominal_threshold)==(t.qval<.05)).all(),p+' '+key+' cutoff')
    return f,d

def expect(d,src,label):
    for k,v in d.items():
        need(float(v)==float(src[k]),f'{label} {k}: {v} vs {src[k]}')

def main(out):
    check_pins()
    check_pins(EXTRA)
    m=checksums(C/'SHA256SUMS')
    md=checksums(R/'MD5SUMS.txt')
    aud={x['panel']:x for x in rows(AUDIT)}
    summaries={x['panel']:x for x in rows(C/'checks/summary.tsv')}
    meta=rows(R/'02-annotation/panels.tsv')
    need(set(summaries)==S and {x['panel'] for x in meta}==set(aud) and len(aud)==len(meta)==22,'Panel universe')
    logs=[]
    history=[]
    for row in meta:
        p=row['panel']
        base=C if p in S else R
        a=aud[p]
        need(int(a['rows'])==int(row['coloc_ready_rows']),p+' original row total')
        for fp in [*(base/'04-qtl-results'/p).glob('*.tsv.gz'),*(base/'thresholds').glob(p+'.*.tsv.gz')]:
            rel=str(fp.relative_to(base))
            need((sha(fp)==m[rel] if p in S else hashes(fp)['md5']==md[rel]),rel)
        f,stats=results(base,p)
        expect({k:stats[k] for k in ('features_tested','coloc_ready_rows')},row,p)
        un=int(a['unusable'])
        if p in S:
            hist,hash20=historical(p)
            old=R/f'04-qtl-results/{p}/{p}.feature.cis_perm.tsv.gz'
            need(hashes(old)['md5']==md[str(old.relative_to(R))],p+' 3.0 feature table')
            original=read(old,['phenotype_id','pval_beta','qval','variant_id','slope']).set_index('phenotype_id')
            need(original.index.is_unique and set(original.index)==set(f.index),p+' tested introns')
            original=original.loc[f.index]
            prev=comparison(original,hist)
            expect(prev,row,p+' baseline')
            new=comparison(f,hist)
            stats.update(new)
            summ=summaries[p]
            oldsig=original.qval<.05
            sig=f.qval<.05
            same=oldsig & (original.variant_id==f.variant_id)
            expect(dict(feature_original_q05=oldsig.sum(),feature_corrected_q05=sig.sum(),
                        feature_gained=(sig & ~oldsig).sum(),feature_lost=(~sig & oldsig).sum(),
                        feature_same_lead_original_q05=same.sum(),feature_same_lead_flips_original_q05=(same & (original.slope*f.slope<0)).sum(),
                        group_corrected_q05=stats['sig_genes_q05_grouped'],conditional_signals=stats['conditional_signals'],
                        credible_sets=stats['susie_cs'],features_with_sets=stats['susie_features'],nonconverged=0,
                        output_rows=stats['coloc_ready_rows'],nominal_pairs=stats['coloc_ready_rows'],nan_slopes=0,chromosome_leads_checked=22),summ,p)
            log=C/f'checks/{p}.build_log.tsv'
            need(sha(log)==m[str(log.relative_to(C))],p+' build log')
            with log.open() as l: b=dict(csv.reader(l,delimiter='\t'))
            expect(dict(N=row['N'],rows_out=summ['output_rows'],rows_in=summ['output_rows'],rows_p_zero=0,
                        rows_no_variant_annotation=0,rows_se_not_finite=summ['unusable'],rows_feature_unannotated=summ['no_gene']),b,p)
            stats['coloc_ready_rows_no_gene']=int(summ['no_gene'])
            un=int(summ['unusable'])
            history.append(dict(panel=p,source_2020_md5=hash20,**{'r30_'+k:v for k,v in prev.items()},**{'r31_'+k:v for k,v in new.items()}))
            row.update({k:str(v) for k,v in stats.items()})
        else:
            expect(stats,row,p+' inherited')
        logs.append(dict(panel=p,source='corrected' if p in S else '3.0',rows=stats['coloc_ready_rows'],unusable_3_0=a['unusable'],unusable_3_1=un,
                         no_gene=row['coloc_ready_rows_no_gene'],features=stats['features_tested'],significant=stats['sig_features_q05'],
                         grouped=stats.get('sig_genes_q05_grouped',''),conditional=stats['conditional_signals'],credible_sets=stats['susie_cs'],
                         with_sets=stats['susie_features'],cutoff_files_checked=2 if p in S else 0))
        print('Verified',p,stats['sig_features_q05'],stats['susie_cs'],un)
    need(sum(x['rows'] for x in logs)==20417075748 and sum(x['unusable_3_1'] for x in logs)==147,'Total')
    out.mkdir()
    put(out/'panels.tsv',meta)
    put(out/'panel_checks.tsv',logs)
    put(out/'historical_overlap.tsv',history)
    print('METADATA VERIFIED',sha(out/'panels.tsv'))

if __name__=='__main__':
    main(Path(sys.argv[1]))
