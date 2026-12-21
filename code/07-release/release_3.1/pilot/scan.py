"""Recompute all chr22 marginal tests from ALT dosages by double-precision least squares."""
import os
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import ndtri, stdtr
from scipy.stats import rankdata


def read_tsv(file, **opts):
    return pd.read_csv(file, sep="\t", keep_default_na=False, **opts)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def residuals(x, q):
    # q includes the intercept. Return unit residuals and their original norms.
    y = x - (x @ q) @ q.T
    d = np.sqrt(np.einsum("ij,ij->i", y, y))
    require(np.isfinite(d).all() and (d > 1e-10).all(), "missing or constant residuals")
    return y / d[:, None], d


def normalized(a):
    rank = rankdata(a, axis=1, method="average")
    return ndtri((rank - 0.5) / rank.max(axis=1, keepdims=True))


def pval(r, df):
    return 2 * stdtr(df, -np.abs(r) * np.sqrt(df / (1.0 - r*r)))


def dosage_matrix(prefix):
    import pgenlib
    # ALT is the release effect allele. Validate IDs before loading rows in file order.
    with prefix.with_suffix(".pvar").open() as f:
        skip = 0
        for line in f:
            if not line.startswith("##"):
                break
            skip += 1
    v = read_tsv(prefix.with_suffix(".pvar"), skiprows=skip, dtype=str)
    require((v["#CHROM"] == "chr22").all() and v.ID.is_unique and
            v.ID.equals(v["#CHROM"] + ":" + v.POS + ":" + v.REF + ":" + v.ALT),
            "GRCh38 allele key mismatch")
    loc = v.POS.to_numpy(dtype=int)
    require((np.diff(loc) >= 0).all(), "unsorted genotypes")
    s = pd.Index(read_tsv(prefix.with_suffix(".psam"), dtype=str)["#IID"])
    require(s.is_unique, "nonunique genotype IDs")
    raw = np.empty((len(v), len(s)), np.float32)
    with pgenlib.PgenReader(bytes(prefix.with_suffix(".pgen"))) as f:
        require(f.get_variant_ct() == len(v) and f.get_raw_sample_ct() == len(s), "genotype dimensions")
        f.read_dosages_range(0, len(v), raw)
    require(raw.min() >= 0 and raw.max() <= 2 and np.any(raw != raw.round()), "invalid ALT dosages")
    return pd.Index(v.ID), loc, s, raw


def scan(g, y, cv, sites, at, reference, names, anchor=None):
    # Block nearby phenotypes for BLAS, then take exactly the cis window for each.
    n = g.shape[1]
    design = np.column_stack([np.ones(n), cv.T])
    require(np.linalg.matrix_rank(design) == design.shape[1], "singular adjustment")
    df = n - design.shape[1] - 1
    q = np.linalg.qr(design, mode="reduced")[0]
    af = g.sum(1, dtype=np.float32) / np.float32(2*n)
    keep = np.flatnonzero(np.minimum(af, 1-af) >= np.float32(0.01))
    left = np.searchsorted(sites[keep], at-1000000)
    right = np.searchsorted(sites[keep], at+1000000, side="right")
    gr, scale = residuals(g[keep].astype(float), q)
    yr, yscale = residuals(y, q)
    require((right > left).all(), "empty cis window")
    # Report the same released variant for every comparison, including loss by MAF.
    ix = np.full(len(g), -1, dtype=int)
    ix[keep] = np.arange(len(keep))
    old = ix[reference]
    require(((old < 0) | ((old >= left) & (old < right))).all(), "baseline lead outside window")
    orig_r = np.einsum("ij,ij->i", yr, gr[old])
    orig_r[old < 0] = np.nan
    top = np.empty(len(at), dtype=int)
    corr = np.empty(len(at))
    for start in range(0, len(at), 64):
        end = min(start+64, len(at))
        a, b = left[start], right[end-1]
        block = yr[start:end] @ gr[a:b].T
        for i, row in enumerate(block, start):
            h = left[i] + np.abs(row[left[i]-a:right[i]-a]).argmax()
            # Prefer the historical lead in an exact or machine-precision tie.
            if old[i] >= 0 and abs(row[h-a])-abs(orig_r[i]) <= 1e-12:
                h = old[i]
            top[i] = h
            corr[i] = row[h-a]
    require(np.isfinite(corr).all() and (np.abs(corr)<1).all(), "invalid fit")
    out = pd.DataFrame(dict(tests=right-left, lead=names[keep[top]], min_p=pval(corr,df),
                 beta=corr*yscale/scale[top], ref_p=pval(orig_r,df),
                 ref_beta=orig_r*yscale/scale[old], ref_af=af[reference],
                 ref_included=(old>=0), lead_af=af[keep[top]]))
    # Unadjusted LD within this arm. A perfect proxy need not be a unique lead.
    def ld2(k1, k2):
        x = g[k1].astype(float)
        z = g[k2].astype(float)
        x -= x.mean(1)[:,None]
        z -= z.mean(1)[:,None]
        with np.errstate(invalid="ignore",divide="ignore"):
            return np.sum(x*z,1)**2 / (np.sum(x*x,1)*np.sum(z*z,1))
    out["ref_ld2"] = ld2(reference, keep[top])
    if anchor is not None:
        out["replay_ld2"] = ld2(anchor, keep[top])
    # Independent full-model check at deterministic loci, without residualization.
    check = np.linspace(0, len(at)-1, 32, dtype=int)
    errs = []
    for i in check:
        xx = np.column_stack([design, g[keep[top[i]]]])
        slope = np.linalg.lstsq(xx,y[i],rcond=None)[0][-1]
        errs.append(abs(slope-out.beta.iat[i]))
    require(max(errs)<1e-8, "direct regression disagrees")
    return out, keep[top], max(errs)


def main():
    release = Path(os.environ["R"])
    folder = Path(os.environ["INPUTS"])
    panel = os.environ["PANEL"]
    meta = read_tsv(release/"02-annotation/panels.tsv").set_index("panel").loc[panel]
    names, sites, sample_index, raw = dosage_matrix(
        release/"00_restricted/genotypes"/meta.genotype_set/"chr22")
    bed = read_tsv(folder/"staged.bed")
    require(bed.phenotype_id.is_unique and (bed["#chr"]=="chr22").all(), "phenotype IDs")
    bed = bed.sort_values(["start","end"],kind="stable").set_index("phenotype_id")
    ann = read_tsv(release/"02-annotation/features_introns.tsv.gz", dtype=str,
                   usecols=["chr_hg38","start_hg38","feature_id","lift_ok","gene_id","gene_name"])
    ann = ann[(ann.chr_hg38=="22") & (ann.lift_ok=="True")].set_index("feature_id")
    require(ann.index.is_unique and set(ann.index)==set(bed.index), "annotation/bed mismatch")
    ann = ann.loc[bed.index]
    require((ann.start_hg38.astype(int)==bed.start).all() and (bed.start+1==bed.end).all(), "coordinates")
    pm = read_tsv(release/"04-qtl-results"/panel/(panel+".feature.cis_perm.tsv.gz"))
    pm = pm[pm.variant_id.str.startswith("chr22:")].set_index("phenotype_id")
    require(pm.index.is_unique and pm.index.isin(bed.index).all(), "released feature mismatch")
    untested = bed.loc[~bed.index.isin(pm.index),"end"].to_numpy()
    if len(untested):
        require(np.array_equal(np.searchsorted(sites,untested-1000000),
                               np.searchsorted(sites,untested+1000000,side="right")), "unexpected omission")
    bed = bed.loc[bed.index.isin(pm.index)]
    pm = pm.loc[bed.index]
    at = bed.end.to_numpy(int)
    targets = names.get_indexer(pm.variant_id)
    require((targets>=0).all() and np.array_equal(sites[targets]-at,pm.start_distance), "lead positions")
    columns = ["num_var","variant_id","slope","pval_nominal","af","qval","pval_nominal_threshold"]
    tab = pm[columns].join(ann[["gene_id","gene_name"]])
    samples = pd.Index(bed.columns[3:])
    require(len(samples)==int(meta.N) and samples.is_unique, "cohort size")
    y0 = bed[samples].to_numpy(float)
    anchor = None
    qc = []
    for arm in ["original","corrected","excluded"]:
        pre = read_tsv(folder/(arm+".pre_rank.tsv"),index_col=0)
        cov = read_tsv(folder/(arm+".cov.tsv"),index_col=0)
        keys = pre.columns
        idx = sample_index.get_indexer(keys)
        require(keys.equals(cov.columns) and keys.is_unique and (idx>=0).all() and
                (keys.equals(samples) if arm!="excluded" else keys.equals(samples[samples.isin(keys)])),
                "sample alignment")
        y = normalized(pre.loc[bed.index].to_numpy(float))
        delta = float(np.max(np.abs(y-y0[:,samples.get_indexer(keys)])))
        cv = cov.to_numpy(float)
        if arm=="original":
            print(panel,"rank reproduction max error",delta,flush=True)
            require(delta<6e-6, "original phenotype mismatch")
            y = y0
        else:
            y = np.asarray(np.char.mod("%.6g",y),float)
            cv = np.asarray(np.char.mod("%.8g",cv),float)
        g = np.ascontiguousarray(raw[:,idx])
        result, lead, err = scan(g,y,cv,sites,at,targets,names,anchor)
        result.index = bed.index
        if arm=="original":
            anchor = lead
            db = np.abs(result.ref_beta - pm.slope)
            dp = np.abs(np.log10(result.ref_p) - np.log10(pm.pval_nominal))
            da = np.abs(result.ref_af - pm.af)
            dn = result.tests != pm.num_var
            print("baseline discrepancies: counts, max |beta|, |log10 P|, |AF|",
                  int(dn.sum()),db.max(),dp.max(),da.max(),flush=True)
            require(not dn.any() and result.ref_included.all() and da.max()<1e-5 and
                    db.max()<1e-3 and dp.max()<0.005 and
                    np.sign(result.ref_beta).equals(np.sign(pm.slope)), "baseline mismatch")
            require(np.max(np.abs(np.log10(result.min_p)-np.log10(pm.pval_nominal)))<0.005,
                    "wrong original minima")
        if arm=="corrected":
            require(np.array_equal(result.tests,pm.num_var), "test sets differed")
        tab = tab.join(result.add_prefix(arm+"_"))
        qc.append(dict(panel=panel,arm=arm,n=len(keys),features=len(result),tests=int(result.tests.sum()),
                       original_max_db=db.max(),original_max_dlogp=dp.max(),original_max_daf=da.max(),
                       rank_difference_from_installed=delta,lstsq_error=err))
        print(panel,arm,"introns",len(result),"pairs",result.tests.sum(),flush=True)
    tab.to_csv("introns.tsv.gz",sep="\t",float_format="%.12g")
    pd.DataFrame(qc).to_csv("scan_qc.tsv",sep="\t",index=False)


if __name__=="__main__":
    main()
