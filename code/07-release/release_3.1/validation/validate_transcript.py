"""Reconcile one inherited mixed-panel transcript minimum. Keep all individual data on Respublica."""
import gzip, os, sys, json, hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import special, stats
from stage import C,R,check_pins,stage_root,need,sha,hashes,checksums
from panels import read
from audit import tabix,receipts

def main():
    check_pins()
    root=stage_root()
    rec=receipts(root)
    mp=C/'mixed-precision-validation'
    need(sha(mp/'diagnose.py')=='0a64079dad2fa6377460c1ceb070a17b3f32c8bf8bd3050d4967c07b8cd7725f','diagnostic version')
    sys.path.insert(0,str(mp))
    import diagnose as diag
    orig=Path(os.environ['S'])
    name='isoqtl_mixed'
    inp=orig/'inputs'/name
    n=617
    k=77
    df=n-k-2
    diag.DF=df
    old=checksums(R/'MD5SUMS.txt')
    for f in ['samples.txt','covariates.tsv']:
        key=f'00_restricted/panel_inputs/{name}/{f}'
        need(hashes(inp/f)['md5']==rec[key]['md5']==old[key],name+' inputs')
    samples=(inp/'samples.txt').read_text().splitlines()
    cov=read(inp/'covariates.tsv').set_index(read(inp/'covariates.tsv').columns[0])
    need(len(samples)==len(set(samples))==n and list(cov.columns)==samples and cov.index.is_unique and len(cov)==k,'sample axis')
    design=np.column_stack((np.ones(n),cov.to_numpy(float).T))
    need(np.isfinite(design).all() and np.linalg.matrix_rank(design)==k+1,'full-rank design')
    feat=f'04-qtl-results/{name}/{name}.feature.cis_perm.tsv.gz'
    mini=f'01-coloc-ready/feature_min_p.{name}.tsv.gz'
    for x in [feat,mini]:
        need(hashes(root/x)['md5']==hashes(R/x)['md5']==old[x],'Inherited file checksum')
    f=read(root/feat).set_index('phenotype_id')
    m=read(root/mini).set_index('feature_id')
    need(f.index.is_unique and m.index.is_unique and set(f.index)==set(m.index) and len(f)==126455,'feature set')
    discrepancy=(m.loc[f.index].min_p/f.pval_nominal-1).abs()
    bad=discrepancy[discrepancy>6e-5]
    need(len(bad)==1,'unexpected exceptions')
    fid=bad.index[0]
    a=f.loc[fid]
    b=m.loc[fid]
    lead=a.variant_id
    chrom,pos,ref,alt=lead.split(':')
    need(lead==b.variant_id_of_min_p and int(pos)==int(b.pos_hg38_of_min_p) and chrom=='chr'+str(int(b.chrom)),'minimum lead')
    bed=inp/'pheno.bed.gz'
    row=None
    with gzip.open(bed,'rb') as g:
        cols=g.readline().decode().rstrip().split('\t')
        need(cols[4:]==samples and cols[3]=='phenotype_id','phenotype order')
        for line_no,line in enumerate(g,1):
            c,start,end,key,rest=line.split(b'\t',4)
            if key.decode()!=fid: continue
            need(row is None and c.decode()==chrom and int(start)+1==int(end),'phenotype identity')
            row=np.asarray(rest.split(),dtype=np.float64)
            center=int(end)
    need(line_no==126703 and row is not None and len(row)==n and int(pos)-center==a.start_distance and np.isfinite(row).all(),'phenotype')
    ids,gt,af=diag.window(root,old,samples,chrom,center)
    need(len(ids)==a.num_var==7487 and lead in ids,'variants in cis window')
    j=ids.get_loc(lead)
    fit=diag.fit64(design,gt,row,j)
    print('Independent fit',fit['ties'],fit['lead_gap'],float(fit['p']),float(fit['beta']),flush=True)
    need(fit['lead_gap']<1e-12 and fit['ties']==1 and abs(af[j]-a.af)<1e-5 and
         abs(fit['beta']-a.slope)<1e-5 and abs(fit['se']-a.slope_se)<1e-5 and fit['beta']*a.slope>0,'OLS check')
    cp=orig/'perm'/name/('feature.'+chrom+'.parquet')
    df0=pd.read_parquet(cp,columns=['variant_id','pval_nominal','slope','num_var'],use_threads=False)
    need(df0.index.is_unique and fid in df0.index,'full precision checkpoint')
    raw=df0.loc[fid]
    six=lambda v:float('%.6g'%v)
    need(raw.variant_id==lead and six(raw.pval_nominal)==a.pval_nominal and six(raw.slope)==a.slope and raw.num_var==a.num_var,'permutation checkpoint')
    table=root/f'01-coloc-ready/{name}.GRCh38.tsv.gz'
    hits=[t.split('\t') for t in tabix(table,f'{chrom[3:]}:{pos}-{pos}') if t.split('\t')[5]==fid and t.split('\t')[16]==lead]
    need(len(hits)==1,'lookup')
    z=hits[0]
    need(len(z)==21 and z[:5]==[chrom[3:],pos,lead[3:],alt,ref] and z[8]=='isoqtl' and z[14]==str(n)
         and float(z[9])==a.slope and float(z[12])==b.min_p and int(z[19])==a.start_distance and z[20]=='TRUE','indexed row')
    # Recover a candidate float32 partial correlation from the rounded nominal P only.
    mag=np.float32(np.sqrt(1-special.betaincinv(df/2,.5,b.min_p)))
    nom=2*stats.t.cdf(-float(mag)*np.sqrt(df/(1-float(mag)**2)),df)
    replay=diag.precision_replay(nom,raw.pval_nominal,fit['corr'])
    print('P replay',float(nom),float(raw.pval_nominal),replay,flush=True)
    need(six(nom)==b.min_p and replay['feature_replay']<1e-11 and replay['corr_float32_steps']<5,'arithmetic paths')
    cutoff=2*special.stdtr(df,special.stdtrit(a.true_df,a.pval_nominal_threshold/2)*np.sqrt(df/a.true_df))
    need(0<cutoff<1 and a.qval<.05 and a.pval_true_df<a.pval_nominal_threshold and
         max(fit['p'],a.pval_nominal,b.min_p)<cutoff,'significance')
    result=dict(panel=name,job=int(os.environ['SLURM_JOB_ID']),status='PASS',checked_features=len(f),
                original_tolerance=6e-5,above_tolerance=len(bad),relative_difference=float(bad.iloc[0]),
                other_max_relative_difference=float(discrepancy[discrepancy<=6e-5].max()),
                key_pair_sha256=hashlib.sha256((fid+'\t'+lead).encode()).hexdigest(),
                nominal_min_p=float(b.min_p),permutation_nominal_p=float(a.pval_nominal),q_value=float(a.qval),
                ols_p=float(fit['p']),ols_effect=float(fit['beta']),delivered_effect=float(a.slope),
                samples=n,covariates=k,residual_df=df,cis_variants=len(ids),unique_maxima=int(fit['ties']),
                same_direction=True,same_lead=True,same_significance=True,ordinary_nominal_cutoff=float(cutoff),
                relative_p_diff_qr_svd=float(fit['qr_p_err']),permutation_replay_relative_diff=float(replay['feature_replay']),
                nominal_replay_matches_export=True,correlation_float32_steps=float(replay['corr_float32_steps']),
                phenotype_sha256=sha(bed),permutation_checkpoint_sha256=sha(cp),script_sha256=sha(Path(__file__)))
    with open(f"transcript-{result['job']}.json",'x') as out:
        json.dump(result,out,indent=2,allow_nan=False)
        out.write('\n')
    print('TRANSCRIPT CHECK PASSED')

if __name__=='__main__':
    main()
