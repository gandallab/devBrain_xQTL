"""Compare the verified pilot phenotypes with the 3.1 effects using the installed ALT dosages and covariates. Aggregate output only."""
import csv, gzip, hashlib, os, sys
from pathlib import Path
import numpy as np, pandas as pd, pgenlib
from scipy.stats import rankdata
from scipy.special import ndtri, stdtr
from io import BytesIO
D=Path(os.environ["WEN_ROOT"]) / "release-3.1-GRCh38"
C=Path(os.environ["WEN_CANDIDATE"])
P=Path(os.environ["D"])
def sha(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()
def run():
    assert sha(C/'SHA256SUMS')=='e034fb097a8d2749ad9a130b6adf155669400def2e5fd2241890714f30baf112'
    sums={s.split(None,1)[1]:s.split()[0] for s in (C/'SHA256SUMS').read_text().splitlines()}
    results=[]
    for a in csv.DictReader((D/'02-annotation/panels.tsv').open(),delimiter='\t'):
        if a['qtl']!='sqtl': continue
        p=a['panel']
        pre=Path('00_restricted/panel_inputs')/p
        g=D/'00_restricted/genotypes'/a['genotype_set']/'chr22'
        samp=(D/pre/'samples.txt').read_text().splitlines()
        for key in ['samples.txt','covariates.tsv','pheno.bed.gz']:
            f=pre/key
            assert sha(C/f)==sums[str(f)]
            if key!='pheno.bed.gz': assert sha(D/f)==sums[str(f)]
        pilot=pd.read_table(P/'00_restricted'/p/'corrected.pre_rank.tsv',index_col=0,keep_default_na=False)
        assert len(pilot)==6547 and pilot.index.is_unique and list(pilot.columns)==samp
        with gzip.open(C/pre/'pheno.bed.gz','rb') as f:
            txt=f.readline()+b''.join(row for row in f if row.startswith(b'chr22\t'))
        bed=pd.read_table(BytesIO(txt),index_col=3,keep_default_na=False)
        del txt
        assert len(bed)==len(pilot) and bed.index.is_unique and set(bed.index)==set(pilot.index) and list(bed.columns[3:])==samp
        y=bed.loc[pilot.index].iloc[:,3:].to_numpy(dtype=float)
        r=rankdata(pilot.to_numpy(dtype=float),axis=1,method='average')
        target=ndtri((r-.5)/r.max(axis=1,keepdims=True))
        assert np.allclose(y,target,atol=1e-10,rtol=5.1e-6)
        m=pd.read_table(D/'04-qtl-results'/p/(p+'.feature.cis_perm.tsv.gz'),usecols=['phenotype_id','variant_id','af','slope','pval_nominal'],index_col='phenotype_id',keep_default_na=False)
        m=m[m.variant_id.str.startswith('chr22:')]
        assert set(m.index)==set(pilot.index) and m.index.is_unique
        m=m.loc[pilot.index]
        ids=pd.Index(pd.read_table(g.with_suffix('.psam'),keep_default_na=False,dtype=str)['#IID'])
        j=ids.get_indexer(samp)
        assert min(j)>=0 and ids.is_unique
        with g.with_suffix('.pvar').open() as f:
            vid=pd.Index([line.split('\t',3)[2] for line in f if not line.startswith('#')])
        loc=vid.get_indexer(m.variant_id)
        assert min(loc)>=0
        x=np.empty_like(y)
        with pgenlib.PgenReader(bytes(g.with_suffix('.pgen'))) as pg:
            v=np.empty(len(ids),dtype=np.float64)
            for i,k in enumerate(loc):
                pg.read_dosages(int(k),v,allele_idx=1)
                x[i,:]=v[j]
        assert x.min()>=0 and x.max()<=2 and abs(.5*x.mean(axis=1)-m.af.to_numpy()).max()<1e-5
        cov=pd.read_table(D/pre/'covariates.tsv',index_col=0,keep_default_na=False)
        assert list(cov.columns)==samp
        design=np.column_stack([np.ones(len(samp)),cov.to_numpy(dtype=float).T])
        q=np.linalg.qr(design,mode='reduced')[0]
        gx=x-(x@q)@q.T
        gy=y-(y@q)@q.T
        slope=(gx*gy).sum(1)/(gx*gx).sum(1)
        df=len(samp)-design.shape[1]-1
        se=np.sqrt(((gy-slope[:,None]*gx)**2).sum(1)/(gx*gx).sum(1)/df)
        pv=2*stdtr(df,-np.abs(slope/se))
        err=abs(np.log10(pv/m.pval_nominal.to_numpy()))
        diff=abs(slope-m.slope.to_numpy())
        row=dict(panel=p,chr22_refits=len(m),sign_mismatches=int(np.sum(slope*m.slope.to_numpy()<=0)),max_abs_slope_difference=float(diff.max()),max_abs_log10_p_difference=float(err.max()))
        print(*row.values(),flush=True)
        assert row['sign_mismatches']==0 and diff.max()<1e-3 and err.max()<.005
        results.append(row)
    assert len(results)==8
    with open('pairing.tsv','x') as out:
        w=csv.DictWriter(out,fieldnames=results[0],delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(results)
    print('PASS',sum(v['chr22_refits'] for v in results))
if __name__=='__main__':
    try:
        run()
    except Exception as e:
        print('Stopped',type(e).__name__,'line',sys.exc_info()[2].tb_next.tb_lineno)
        sys.exit(2)
