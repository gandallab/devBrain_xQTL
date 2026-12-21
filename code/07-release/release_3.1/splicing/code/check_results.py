"""Reconcile the eight-panel rerun's nominal, permutation, conditional, SuSiE and conversion stages."""
import json,os,subprocess,sys
from pathlib import Path
import numpy as np
import pandas as pd
from build import read,check

def check_fits(root, p, release):
    panel=read(release/"02-annotation/panels.tsv",index_col="panel").loc[p]
    f=read(root/f"perm/{p}/{p}.feature.cis_perm.tsv.gz",index_col="phenotype_id",float_precision="round_trip")
    sig=set(f.index[f.qval<.05])
    nom=root/"nominal"/p
    led=[json.loads((nom/f"chr{c}.done").read_text()) for c in range(1,23)]
    check([int(r["chr"]) for r in led]==list(range(1,23)),"nominal coverage")
    n=sum(r["pairs"] for r in led)
    check(n==int(panel.coloc_ready_rows)==int(f.num_var.sum()),"number of pairs")
    check(sum(r["features"] for r in led)==panel.features_in_bed,"number of features")
    ind=read(root/f"finemap/{p}/{p}.cis_independent_qtl.tsv.gz")
    check(set(ind.phenotype_id)==sig and not ind.duplicated(["phenotype_id","rank"]).any()
          and np.isfinite(ind[["slope","pval_beta"]].to_numpy()).all(),"conditional coverage")
    su=read(root/f"finemap_exact/{p}/{p}.susie_cs.tsv.gz")
    check(set(su.phenotype_id)<=sig and not su.duplicated(["phenotype_id","cs_id","variant_id"]).any()
          and su.min_abs_corr.ge(.5).all() and su.pip.between(0,1).all(),"credible sets")
    sets=su.groupby(["phenotype_id","cs_id"])
    check((sets.size()==sets.cs_size.first()).all() and sets.pip.sum().ge(.9499).all(),"credible set sizes or coverage")
    calls=pd.concat([read(root/f"finemap_exact/{p}/calls.chr{c}.tsv") for c in range(1,23)],ignore_index=True)
    check(len(calls)==len(sig),"fine mapping fit count")
    return dict(nominal_pairs=n,nan_slopes=sum(r["nan_slope"] for r in led),
                conditional_signals=len(ind),significant=len(sig),credible_sets=sets.ngroups,
                features_with_sets=su.phenotype_id.nunique(),nonconverged=int((calls.converged==False).sum()))

def check_tables(root,p,release):
    stats=read(root/f"coloc_ready/{p}/build_log.tsv",header=None,index_col=0).iloc[:,0]
    m=read(release/"02-annotation/panels.tsv",index_col="panel").loc[p]
    check(int(stats["N"])==m.N and int(stats["rows_in"])==int(stats["rows_out"])==m.coloc_ready_rows
          and int(stats["rows_no_variant_annotation"])==0,"nominal conversion")
    d=root/"01-coloc-ready"
    table=d/f"{p}.GRCh38.tsv.gz"
    check(table.stat().st_size==int(stats["bytes"]) and Path(str(table)+".tbi").stat().st_size>0,"indexed output")
    chroms=subprocess.check_output(["tabix","-l",str(table)],text=True).splitlines()
    check(chroms==list(map(str,range(1,23))),"chromosome index")
    # Verify a representative interval on every chromosome by checking the first lead per chromosome.
    f=read(root/f"perm/{p}/{p}.feature.cis_perm.tsv.gz",index_col="phenotype_id",float_precision="round_trip")
    fm=read(d/f"feature_min_p.{p}.tsv.gz",index_col="feature_id")
    check(fm.index.is_unique and set(fm.index)==set(f.index),"feature coverage")
    fm=fm.loc[f.index]
    err=np.abs(fm.min_p/f.pval_nominal-1)
    check(np.isfinite(err).all() and err.max()<=6e-5,"minimum P mismatches")
    for chrom in chroms:
        hit=f[f.variant_id.str.startswith("chr"+chrom+":")].iloc[0]
        key=hit.variant_id
        _,pos,ref,alt=key.split(":")
        lines=subprocess.check_output(["tabix",str(table),f"{chrom}:{pos}-{pos}"],text=True).splitlines()
        rows=[r.split("\t") for r in lines]
        matches=[r for r in rows if r[5]==str(hit.name) and r[16]==key]
        check(len(matches)==1,"missing lead from indexed table")
        r=matches[0]
        check(len(r)==21 and r[:5]==[chrom,pos,key[3:],alt,ref] and int(r[14])==int(m.N)
              and r[8]=="sqtl" and abs(float(r[12])/hit.pval_nominal-1)<6e-5
              and abs(float(r[9])-hit.slope)<1e-3 and int(r[19])==int(hit.start_distance),"indexed lead")
    return dict(output_rows=int(stats["rows_out"]),unusable=int(stats["rows_se_not_finite"]),
                no_gene=int(stats["rows_feature_unannotated"]),max_relative_min_p_error=float(err.max()),
                chromosome_leads_checked=len(chroms))

if __name__=="__main__":
    p=os.environ["P"]
    which=sys.argv[1]
    fn={"fits":check_fits,"tables":check_tables}[which]
    stats=fn(Path(os.environ["A"]),p,Path(os.environ["R"]))
    with Path(f"checks/{p}.{which}.json").open("x") as f:
        json.dump(stats,f,indent=2)
    print(p,which,stats)
