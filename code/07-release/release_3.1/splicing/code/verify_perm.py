"""Check new permutation tables and publish ordinary-P conversions separately."""
import json,os
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.special import stdtr,stdtrit,betainc,betaincinv
from build import read,check

def nominal_threshold(raw, fitted, df):
    t=stdtrit(fitted,np.asarray(raw)/2)
    cut=2*stdtr(df,t*np.sqrt(df/fitted))
    other=betainc(df/2,0.5,betaincinv(fitted/2,0.5,raw))
    check(np.isfinite(cut).all() and (cut>0).all() and (cut<1).all() and
          np.allclose(cut,other,rtol=1e-7,atol=0),"threshold conversion")
    return cut

def main():
    p=os.environ["P"]
    rel=Path(os.environ["R"])
    out=Path("perm")/p
    m=read("inputs/manifest_r3.tsv",index_col="panel").loc[p]
    df=int(m.n_r3-m.n_cov_r3-2)
    totals=dict(panel=p,df=df)
    for mode,col in [("feature","phenotype_id"),("group","group_id")]:
        file=p+"."+mode+".cis_perm.tsv.gz"
        t=read(out/file,index_col=col,float_precision="round_trip")
        orig=read(rel/"04-qtl-results"/p/file,index_col=col)
        check(t.index.is_unique and orig.index.is_unique and set(t.index)==set(orig.index),"tested set changed")
        orig=orig.loc[t.index]
        if mode=="feature":
            check(np.array_equal(t.num_var,orig.num_var),"variant counts changed")
        else:
            check(np.array_equal(t.group_size,orig.group_size),"group composition changed")
        for k in ["pval_nominal","pval_beta","pval_true_df","pval_nominal_threshold","qval","pval_perm"]:
            check(t[k].between(0,1).all(),"invalid probability")
        check((t.true_df>0).all() and (t.num_var>0).all() and
              np.isfinite(t[["slope","slope_se","af"]].values).all() and
              (t.sort_values("pval_beta").qval.diff().dropna()>=-1e-12).all(),"QTL statistics")
        # Match both the release's strict definition and tensorQTL's internal <= gate or stop.
        check(not (t.qval==.05).any(),"exact q boundary needs reconciliation")
        sig=t.qval<.05
        fitted=t.true_df.to_numpy()
        raw=t.pval_nominal_threshold.to_numpy()
        cut=nominal_threshold(raw,fitted,df)
        check(np.array_equal(t.pval_true_df<raw,sig) and np.array_equal(t.pval_nominal<cut,sig),
              "q decision and threshold scale disagree")
        pd.DataFrame({"nominal_p_cutoff":cut},index=t.index).to_csv(out/(p+"."+mode+".cutoffs.tsv.gz"),sep="\t")
        old=orig.qval<.05
        values=dict(tested=len(t),original_q05=int(old.sum()),corrected_q05=int(sig.sum()),
                    lost=int((old&~sig).sum()),gained=int((~old&sig).sum()),
                    changed_lead_original_q05=int((old & (orig.variant_id!=t.variant_id)).sum()),
                    literal_threshold_mismatches=int(((t.pval_nominal<raw)!=sig).sum()))
        if mode=="feature":
            check(len(t)==int(read(rel/"02-annotation/panels.tsv",index_col="panel").loc[p,"features_tested"]),
                  "panel count")
            # Compare released and corrected statistics at shared lead variants only.
            same=old & (orig.variant_id==t.variant_id)
            values.update(same_lead_original_q05=int(same.sum()),
                          same_lead_flips_original_q05=int((same & (t.slope*orig.slope<0)).sum()))
            pilot=read(Path(os.environ["D"])/"primary/introns"/(p+".tsv.gz"),index_col=0)
            z=t.loc[pilot.index]
            err=abs(np.log10(z.pval_nominal/pilot.corrected_min_p))
            check((z.num_var==pilot.corrected_tests).all() and np.isfinite(err).all() and err.max()<.005,
                  "production chromosome 22 vs corrected pilot")
            shared=z.variant_id==pilot.corrected_lead
            check(((z.slope[shared]-pilot.corrected_beta[shared]).abs()<1e-3).all(),
                  "production chr22 beta")
            values.update(chr22_max_delta_log10p=float(err.max()),chr22_lead_diff=int((~shared).sum()))
        print(p,mode,values)
        totals[mode]=values
    with (Path("checks")/(p+".permutation.json")).open("x") as f:
        json.dump(totals,f,indent=2)

if __name__=="__main__":
    main()
