"""Build panel inputs from the verified adjusted matrix, never the old phenotype BED."""
import gzip
import os
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import ndtri
from scipy.stats import rankdata

def check(condition, msg):
    if not condition:
        raise ValueError(msg)

def read(file, **kw):
    return pd.read_table(file, keep_default_na=False, **kw)

def normal(x):
    check(np.isfinite(x).all() and (np.ptp(x, axis=1)>0).all(), "constant/missing input")
    r = rankdata(x, axis=1, method="average")
    return ndtri((r - .5) / r.max(axis=1, keepdims=True))

def main():
    root, release, pilot = [Path(os.environ[k]) for k in ["A","R","D"]]
    sys.path.insert(0,str(root/"rawcode"))
    from tq_common import read_bed_sorted, read_cov, fastqtl_normal
    panel = os.environ["P"]
    rec = read(release/"02-annotation/panels.tsv",index_col="panel").loc[panel]
    check(rec.qtl=="sqtl","unexpected panel")
    inp = release/"00_restricted/panel_inputs"/panel
    ref = pilot/"00_restricted"/panel
    out = root/"inputs"/panel
    out.mkdir()
    samples = (inp/"samples.txt").read_text().splitlines()
    check(len(set(samples))==len(samples)==rec.N,"mapping cohort")
    for c in range(1,23):
        s = read(release/"00_restricted/genotypes"/rec.genotype_set/f"chr{c}.psam",dtype=str)["#IID"]
        check(s.is_unique and set(samples)<=set(s),"panel-genotype alignment")
    cov = read(ref/"corrected.cov.tsv",index_col=0)
    trained = read(ref/"corrected.training_factors.tsv",index_col=0)
    old = read(inp/"covariates.tsv",index_col=0)
    check(list(cov.columns)==samples and cov.columns.equals(old.columns) and
          cov.index.is_unique and old.index.equals(cov.index),"covariate axes")
    hcp = [f"HCP{i}" for i in range(1,int(rec.n_hcp)+1)]
    check(list(trained.index)==hcp and np.array_equal(cov.loc[hcp],trained[samples]),"training factors")
    check(np.allclose(old.drop(index=hcp),cov.drop(index=hcp),atol=1e-13,rtol=1e-12),"other covariates")
    cov.to_csv(out/"covariates.tsv",sep="\t",float_format="%.8g")
    loaded = read_cov(out/"covariates.tsv")
    check(list(loaded.index)==samples and list(loaded.columns)==list(cov.index)
          and np.array_equal(loaded.to_numpy(),np.asarray(np.char.mod("%.8g",cov.to_numpy()),float).T)
          and np.linalg.matrix_rank(np.column_stack([np.ones(len(samples)),loaded]))==len(cov)+1,"covariate serialization")
    (out/"samples.txt").write_bytes((inp/"samples.txt").read_bytes())

    fields = ["feature_id","lift_ok","chr_hg38","start_hg38","end_hg38","cluster","gene_id"]
    ann = read(release/"02-annotation/features_introns.tsv.gz",dtype=str,usecols=fields).set_index("feature_id")
    check(ann.index.is_unique,"annotation duplicate")
    ann = ann[ann.lift_ok=="True"].copy()
    ann["chrom"] = ann.chr_hg38.str.removeprefix("chr").str.removesuffix(".0")
    ann = ann[ann.chrom.isin([str(c) for c in range(1,23)])].copy()
    ann["chrom"] = ann.chrom.astype(int)
    ann["start"] = pd.to_numeric(ann.start_hg38).astype("int64")
    ann["end"] = ann.start + 1
    check(len(ann)==rec.features_in_bed and ann.start.ge(0).all(),"autosomal coordinates")
    source = root/"materials/corrected.tsv"
    observed = []
    data = np.empty((273167,len(samples)),dtype=np.float64)
    for part in read(source,usecols=["id",*samples],chunksize=4096):
        i = len(observed)
        data[i:i+len(part)] = part[samples].to_numpy(float)
        observed.extend(part.id)
    idx = pd.Index(observed)
    check(len(idx)==len(data) and idx.is_unique and ann.index.isin(idx).all(),"adjusted feature alignment")
    ann = ann.loc[idx[idx.isin(ann.index)]].sort_values(["chrom","start","end"],kind="stable")
    ann.index.name="phenotype_id"
    groups = ann[["gene_id","cluster","end_hg38"]].rename(columns={"gene_id":"grp"})
    groups.to_csv(out/"groups.tsv",sep="\t")
    bed = out/"pheno.bed.gz"
    with gzip.open(bed,mode="xt",compresslevel=2) as handle:
        for i in range(0,len(ann),2048):
            a=ann.iloc[i:i+2048]
            vals = normal(data[idx.get_indexer(a.index)])
            frame = pd.DataFrame(vals,columns=samples)
            frame.insert(0,"phenotype_id",a.index)
            frame.insert(0,"end",a.end.to_numpy())
            frame.insert(0,"start",a.start.to_numpy())
            frame.insert(0,"#chr","chr"+a.chrom.astype(str).to_numpy())
            frame.to_csv(handle,sep="\t",index=False,header=i==0,float_format="%.6g")
    refdata=read(ref/"corrected.pre_rank.tsv",index_col=0)
    check(refdata.index.is_unique and len(refdata)==6547 and list(refdata.columns)==samples and
          set(refdata.index)==set(ann.index[ann.chrom==22]),"pilot coordinates")
    check(np.array_equal(data[idx.get_indexer(refdata.index)],refdata.to_numpy(float)),"adjusted pilot values")
    del data
    truth = fastqtl_normal(refdata)
    y,pos=read_bed_sorted(bed)
    check(y.index.is_unique and set(y.index)==set(ann.index) and list(y.columns)==samples and
          np.isfinite(y.values).all() and (pos["pos"]==ann.loc[y.index,"end"]).all() and
          (pos.chr=="chr"+ann.loc[y.index,"chrom"].astype(str)).all(),"BED round trip")
    check(np.array_equal(y.loc[truth.index].to_numpy(),np.asarray(np.char.mod("%.6g",truth.to_numpy()),float)),
          "pilot rank reproduction")
    row = dict(panel=panel,genotype_set=rec.genotype_set,n_r3=len(samples),n_hcp=len(hcp),
               n_cov_r3=len(cov),features_r3=len(y),chr22_verified=len(truth))
    pd.DataFrame([row]).to_csv(out/"manifest_row.tsv",sep="\t",index=False)
    print(panel, "BED, factors, all chromosome 22 inputs verified", len(y), len(samples), len(truth))

if __name__=="__main__":
    main()
