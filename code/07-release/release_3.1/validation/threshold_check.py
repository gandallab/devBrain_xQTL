# Assess how the stored fields reproduce the q-value decisions on both types of test.
import os
from pathlib import Path
import pandas as pd, numpy as np, csv
from scipy.special import betainc,betaincinv
D=Path(os.environ["WEN_ROOT"]) / "release-3.1-GRCh38"
def table(p,**kw):
    return pd.read_table(p,keep_default_na=False,**kw)
result=[]
for a in csv.DictReader((D/'02-annotation/panels.tsv').open(),delimiter='\t'):
    p=a['panel']
    des=table(D/'00_restricted/panel_inputs'/p/'covariates.tsv',index_col=0).to_numpy(float).T
    assert len(des)==int(a['N']) and np.linalg.matrix_rank(np.column_stack([np.ones(len(des)),des]))==des.shape[1]+1
    df=len(des)-des.shape[1]-2
    for mode in (['feature'] if p.startswith('eqtl_') else ['feature','group']):
        f=table(D/'04-qtl-results'/p/(p+'.'+mode+'.cis_perm.tsv.gz'),usecols='true_df qval pval_nominal pval_nominal_threshold pval_true_df'.split())
        t=f.pval_nominal_threshold.to_numpy()
        fitted=f.true_df.to_numpy()
        assert (0<t).all() and (t<1).all() and (fitted>0).all()
        cut=betainc(df/2,.5,betaincinv(fitted/2,.5,t))
        assert (0<cut).all() and (cut<1).all()
        call=f.qval<.05
        assert int(call.sum())==int(float(a['sig_features_q05' if mode=='feature' else 'sig_genes_q05_grouped']))
        raw=f.pval_nominal<t
        vals=dict(panel=p,mode=mode,tested=len(f),q05=int(call.sum()),q_equal_005=int((f.qval==.05).sum()),wrong_scale_discordant=int((raw!=call).sum()),wrong_scale_extra=int((raw&~call).sum()),wrong_scale_missed=int((call&~raw).sum()),fitted_scale_discordant=int(((f.pval_true_df<t)!=call).sum()),converted_scale_discordant=int(((f.pval_nominal<cut)!=call).sum()))
        print(*vals.values())
        result.append(vals)
assert len(result)==36
with open('threshold_audit.tsv','x') as h:
    wr=csv.DictWriter(h,fieldnames=result[0].keys(),delimiter='\t',lineterminator='\n')
    wr.writeheader()
    wr.writerows(result)
print('Threshold check complete.')
