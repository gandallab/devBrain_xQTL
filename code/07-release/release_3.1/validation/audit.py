"""Check the physical release copies, including every indexed panel and chromosome."""
from pathlib import Path
import gzip, hashlib, json, math, os, subprocess, sys
import numpy as np
import pandas as pd
from stage import C,D,R,S,sha,need,fingerprint,perms,plan,stage_root
from panels import read,rows,put,expect

HEADER='chrom pos snp effect_allele other_allele feature_id gene_symbol ensg modality beta se z p_value maf n dataset variant_id rsid pos_hg19 tss_dist coloc_usable'.split()
CHROMS=[str(c) for c in range(1,23)]
TABIX='tabix'
PANEL_SHA='ddb649609968f4c9ddf7249f9566f452b0f9b01c20f599aca4a7f0a0d6fd7e41'
TRANSCRIPT=Path('transcript-29392678.json')
TRANSCRIPT_SHA='e16324d2f5438adc5dc071d8b8915dcb9131979acd948b224c36355b48133d2e'

def check_inherited_case(feat,minima,err):
    need(sha(TRANSCRIPT)==TRANSCRIPT_SHA,'Targeted validation digest')
    info=json.loads(TRANSCRIPT.read_text())
    need(info['status']=='PASS' and info['same_direction'] and info['same_lead'] and info['same_significance']
         and info['unique_maxima']==1 and info['script_sha256']==sha(Path('validate_transcript.py')),'Transcript evidence')
    fid,=err.index[err>6e-5]
    lead=feat.at[fid,'variant_id']
    need(hashlib.sha256((fid+'\t'+lead).encode()).hexdigest()==info['key_pair_sha256']
         and minima.at[fid,'variant_id_of_min_p']==lead
         and minima.at[fid,'min_p']==info['nominal_min_p'] and feat.at[fid,'pval_nominal']==info['permutation_nominal_p']
         and feat.at[fid,'slope']==info['delivered_effect'] and feat.at[fid,'qval']==info['q_value']
         and int(feat.at[fid,'num_var'])==info['cis_variants'] and len(feat)==info['checked_features'],
         'Inherited exception identity')

def receipts(root):
    log=Path('verified.jsonl')
    need(Path('stage.ok').read_text().strip()==sha(log),'Incomplete or changed readback log')
    inventory=plan()
    data={}
    for line in log.read_text().splitlines():
        row=json.loads(line)
        rel=row['path']
        need(rel not in data and all(row[k]==v for k,v in inventory[rel].items()),rel)
        need(row['ref']==row['sha256' if row['origin']=='candidate' else 'md5'],f'Unverified source {rel}')
        f=root/rel
        # Linux assigns NFS device numbers per host. Compare the mount locally
        # and the inode, size, mtime and ctime against the writing node.
        fp=fingerprint(f)
        need(f.resolve()==f and fp[0]==root.stat().st_dev and fp[1:]==row['fp'][1:] and fp[2]==row['size'],f'File changed after readback {rel}')
        perms(f)
        data[rel]=row
    need(data.keys()==inventory.keys(),'Incomplete copy')
    return data

def tabix(*args):
    return subprocess.check_output([TABIX,*map(str,args)],text=True).splitlines()

def probe(table, panel, record, fid, vid, n):
    ch,pos,ref,alt=vid.split(':')
    chrom=ch.removeprefix('chr')
    hits=[r.split('\t') for r in tabix(table,f'{chrom}:{pos}-{pos}')]
    rows=[r for r in hits if len(r)==21 and r[5]==fid and r[16]==vid]
    tag=panel+' chr'+chrom
    need(len(rows)==1,tag+' lead count')
    r=rows[0]
    need(r[:5]==[chrom,pos,vid[3:],alt,ref] and r[8]==panel.split('_')[0] and int(r[14])==n
         and r[15]=='Wen2024_fetalbrain_'+panel and int(r[19])==int(record.start_distance),tag+' schema/alleles')
    delta=abs(float(r[12])/float(record.pval_nominal)-1)
    need(delta<=6e-5 and 0<float(r[12])<=1 and abs(float(r[9])-float(record.slope))<1e-3
         and float(r[9])*float(record.slope)>=0 and 0.00999<=float(r[13])<=.5
         and r[20]=='TRUE' and math.isfinite(float(r[10])) and float(r[10])>0,tag+' nominal')
    return delta

def main(meta,out):
    root=stage_root()
    need(not os.path.lexists(D),'Already installed')
    audit_panels(root,meta,out)

def audit_panels(root,meta,out):
    """Read a verified staged or installed tree. Write evidence only to a new output directory."""
    data=receipts(root)
    need(sha(meta/'panels.tsv')==PANEL_SHA,'Panel digest')
    summaries={x['panel']:x for x in rows(C/'checks/summary.tsv')}
    audit=[]
    checks=[]
    groups={}
    for row in rows(meta/'panels.tsv'):
        p=row['panel']
        n=int(row['N'])
        panel_dir=root/'00_restricted/panel_inputs'/p
        samples=(panel_dir/'samples.txt').read_text().splitlines()
        need(len(samples)==len(set(samples))==n and (panel_dir/'samples.txt').read_bytes()==(R/'00_restricted/panel_inputs'/p/'samples.txt').read_bytes(),p+' samples')
        groups[p]=set(samples)
        cov=pd.read_table(panel_dir/'covariates.tsv',index_col=0,keep_default_na=False)
        need(list(cov.columns)==samples and cov.index.is_unique and np.isfinite(cov.to_numpy(dtype=float)).all(),p+' covariates')
        for ch in CHROMS:
            ids=pd.read_table(root/f"00_restricted/genotypes/{row['genotype_set']}/chr{ch}.psam",usecols=['#IID'],dtype=str,keep_default_na=False)['#IID']
            need(ids.is_unique and groups[p]<=set(ids),p+' genotype samples')
        table=root/f'01-coloc-ready/{p}.GRCh38.tsv.gz'
        with gzip.open(table,'rt') as h:
            need(h.readline().rstrip('\n').split('\t')==HEADER,p+' table header')
        need(tabix('-l',table)==CHROMS,p+' index')
        feat=read(root/f'04-qtl-results/{p}/{p}.feature.cis_perm.tsv.gz',
                  ['phenotype_id','num_var','variant_id','qval','slope','pval_nominal','start_distance']).set_index('phenotype_id')
        minima=read(root/f'01-coloc-ready/feature_min_p.{p}.tsv.gz').set_index('feature_id')
        need(minima.index.is_unique and feat.index.is_unique and set(minima.index)==set(feat.index),p+' minimum set')
        minima=minima.loc[feat.index]
        expect(dict(features_tested=len(feat),sig_features_q05=feat.qval.lt(.05).sum(),coloc_ready_rows=feat.num_var.sum()),row,p)
        err=(minima.min_p/feat.pval_nominal-1).abs()
        need(np.isfinite(err).all() and (minima.min_p>0).all() and minima.min_p.le(1).all(),p+' minimum P')
        exceptions=int(err.gt(6e-5).sum())
        expected={'sqtl_mixed':2,'isoqtl_mixed':1}.get(p,0)
        need(exceptions==expected,p+f' unexpected minima {exceptions} max={err.max()}')
        if p=='isoqtl_mixed':
            check_inherited_case(feat,minima,err)
        if p in S:
            need(math.isclose(float(err.max()),float(summaries[p]['max_relative_min_p_error']),abs_tol=1e-12),p+' maximum error changed')
        chroms=feat.variant_id.str.split(':',n=1).str[0].str.removeprefix('chr')
        need(set(chroms)==set(CHROMS) and (chroms==minima.chrom.astype(str)).all(),p+' chromosome')
        picks=feat.groupby(chroms,sort=False).head(1)
        need(len(picks)==22,p+' lead selection')
        maxdiff=0.
        for fid,rec in picks.iterrows():
            diff=probe(table,p,rec,str(fid),rec.variant_id,n)
            maxdiff=max(maxdiff,diff)
            checks.append(dict(panel=p,region=rec.variant_id.split(':')[0][3:]+':'+rec.variant_id.split(':')[1],feature_id=fid,
                               variant_id=rec.variant_id,N=n,pval_nominal=rec.pval_nominal,slope=rec.slope,start_distance=rec.start_distance))
        audit.append(dict(panel=p,N=n,covariates=len(cov),genotype_chromosomes=22,features=len(feat),row_total_from_num_var=int(feat.num_var.sum()),
                          known_minimum_p_exceptions=exceptions,max_relative_minimum_p_difference=float(err.max()),tabix_leads=len(picks),max_relative_indexed_p_difference=maxdiff))
        print('Checked',p,len(feat),exceptions,maxdiff,flush=True)
    for a,b in [('female','male'),('tri1','tri2'),('eur','amr'),('eur','afr'),('amr','afr')]:
        need(groups['sqtl_'+a].isdisjoint(groups['sqtl_'+b]),'Overlap '+a+' '+b)
    need(len(checks)==484 and len(audit)==22,'Panel coverage')
    need(data==receipts(root),'Receipts changed')
    out.mkdir()
    put(out/'installed_checks.tsv',audit)
    put(out/'lead_queries.tsv',checks)
    with (out/'audit.ok').open('x') as h:
        print(json.dumps({k:sha(out/k) for k in ('installed_checks.tsv','lead_queries.tsv')}),file=h)
    print('READY FOR PACKAGING',len(data),len(audit),len(checks))

if __name__=='__main__':
    main(Path(sys.argv[1]),Path(sys.argv[2]))
