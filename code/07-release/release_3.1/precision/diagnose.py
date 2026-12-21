"""Read-only diagnosis of the two mixed-panel table discrepancies."""
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from importlib.metadata import version

import numpy as np
import pandas as pd
import pgenlib
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
from scipy import special, stats

PANEL = "sqtl_mixed"
TOL = 6e-5
N = 631
NCOV = 47
DF = N - NCOV - 2
WINDOW = 1_000_000


def require(ok, reason):
    if not ok:
        raise RuntimeError(reason)


def digest(path, method="sha256"):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, method).hexdigest()


def table(path, **kwargs):
    return pd.read_table(path, keep_default_na=False, **kwargs)


def callers(a):
    """Apply the production check as written, before evaluating the two exceptions."""
    perm = a / "perm" / PANEL
    f = table(perm / f"{PANEL}.feature.cis_perm.tsv.gz", index_col="phenotype_id",
              float_precision="round_trip")
    fm = table(a / "01-coloc-ready" / f"feature_min_p.{PANEL}.tsv.gz", index_col="feature_id")
    require(f.index.is_unique and fm.index.is_unique and set(f.index) == set(fm.index), "coverage")
    fm = fm.loc[f.index]
    error = (fm.min_p / f.pval_nominal - 1).abs()
    require(np.isfinite(error).all() and fm.min_p.gt(0).all() and f.pval_nominal.gt(0).all(), "P range")
    bad = error[error > TOL].sort_values()
    require(len(f) == 270167 and len(bad) == 2, "unexpected exception set")
    cuts = table(perm / f"{PANEL}.feature.cutoffs.tsv.gz", index_col=0, float_precision="round_trip")
    require(cuts.index.is_unique and set(cuts.index) == set(f.index), "cutoff coverage")
    require((fm.loc[bad.index].variant_id_of_min_p == f.loc[bad.index].variant_id).all(),
            "different stored leads")
    return f, fm.loc[bad.index], cuts.nominal_p_cutoff.loc[bad.index], error


def panel_data(a, r, wanted):
    """Read the serialized phenotypes and covariates. Retain only the two target rows."""
    folder = a / "inputs" / PANEL
    samples = (folder / "samples.txt").read_text().splitlines()
    original = r / "00_restricted/panel_inputs" / PANEL / "samples.txt"
    require(len(set(samples)) == len(samples) == N and original.read_text().splitlines() == samples,
            "mapping sample axis")
    cov = table(folder / "covariates.tsv", index_col=0, float_precision="round_trip")
    require(list(cov.columns) == samples and cov.index.is_unique and len(cov) == NCOV, "covariates")
    design = np.column_stack((np.ones(N), cov.to_numpy(dtype=np.float64).T))
    require(np.isfinite(design).all() and np.linalg.matrix_rank(design) == NCOV + 1, "adjustment rank")
    rows = {}
    counts = {}
    with gzip.open(folder / "pheno.bed.gz", "rb") as bed:
        header = bed.readline().decode().rstrip().split("\t")
        require(header[4:] == samples and header[3] == "phenotype_id", "phenotype sample axis")
        for line in bed:
            chrom, start, end, key, values = line.split(b"\t", 4)
            key = key.decode()
            idx = counts.get(chrom, 0)
            counts[chrom] = idx + 1
            if key in wanted:
                require(key not in rows and int(end) == int(start) + 1, "nonunique phenotype or coordinate")
                y = np.asarray(values.split(), dtype=np.float64)
                require(y.shape == (N,) and np.isfinite(y).all(), "phenotype values")
                rows[key] = (chrom.decode(), int(end), idx // 1500, y)
    require(set(rows) == set(wanted) and sum(counts.values()) == 271099, "target selection")
    return samples, design, rows


def window(r, manifest, samples, chrom, pos):
    """Independently extract the entire inclusive cis interval from the release PLINK files."""
    base = Path("00_restricted/genotypes/mixed") / chrom
    paths = {}
    for ext in (".pgen", ".pvar", ".psam"):
        name = base.with_suffix(ext)
        paths[ext] = r / name
        require(digest(r / name, "md5") == manifest[str(name)], "genotype checksum")
    ids = pd.Index(table(paths[".psam"], dtype=str)["#IID"])
    ix = ids.get_indexer(samples)
    require(ids.is_unique and (ix >= 0).all() and list(ids[ix]) == samples, "dosage sample selection")
    # Use the PVAR row ordinal, not a string lookup into a sorted or filtered table.
    keys = []
    first = None
    with paths[".pvar"].open() as fh:
        header = next(line for line in fh if not line.startswith("##"))
        require(header.split()[:5] == ["#CHROM", "POS", "ID", "REF", "ALT"], "variant header")
        prev = 0
        for i, line in enumerate(fh):
            c, site, key, ref, alt = line.split()[:5]
            here = int(site)
            require(here >= prev and c == chrom, "variant order")
            prev = here
            if abs(here - pos) <= WINDOW:
                require("," not in alt and key == ":".join([chrom, site, ref, alt]), "REF/ALT key")
                if first is None:
                    first = i
                require(i == first + len(keys), "noncontiguous window")
                keys.append(key)
    require(first is not None and len(keys) == len(set(keys)), "empty or duplicate window")
    g = np.empty((len(keys), len(ids)), dtype=np.float64)
    with pgenlib.PgenReader(bytes(paths[".pgen"])) as reader:
        require(reader.get_variant_ct() == i + 1 and reader.get_raw_sample_ct() == len(ids), "PGEN shape")
        reader.read_dosages_range(first, first + len(keys), g, allele_idx=1)
    g = np.ascontiguousarray(g[:, ix])
    require(np.isfinite(g).all() and g.min() >= 0 and g.max() <= 2, "ALT dose range")
    af = g.mean(axis=1) / 2
    keep = np.minimum(af, 1 - af) >= .01
    return pd.Index(keys)[keep], g[keep], af[keep]


def fit64(c, g, y, lead):
    """Full-design SVD and independent QR partial correlation across the whole window."""
    require(c.dtype == g.dtype == y.dtype == np.float64, "input precision")
    x = np.column_stack([c, g[lead]])
    u, singular, vt = np.linalg.svd(x, full_matrices=False)
    df = x.shape[0] - x.shape[1]
    require(df == DF and singular[-1] > singular[0] * np.finfo(float).eps * max(x.shape), "OLS rank")
    beta = vt.T @ ((u.T @ y) / singular)
    residual = y - x @ beta
    se = np.linalg.norm(vt[:, -1] / singular) * np.sqrt(residual @ residual / df)
    p = 2 * stats.t.sf(abs(beta[-1]) / se, df)

    q, _ = np.linalg.qr(c, mode="reduced")
    yr = y - q @ (q.T @ y)
    gr = g - (g @ q) @ q.T
    sizes = np.linalg.norm(gr, axis=1)
    require((sizes > 1e-10).all(), "degenerate genotype")
    corr = (gr @ yr) / (sizes * np.linalg.norm(yr))
    require(np.isfinite(corr).all() and np.max(np.abs(corr)) < 1, "partial correlations")
    best = np.abs(corr).max()
    r = corr[lead]
    b2 = gr[lead] @ yr / sizes[lead] ** 2
    p2 = special.betainc(df / 2, .5, 1 - r * r)
    require(0 < p <= 1 and abs(p2 / p - 1) < 1e-9 and abs(b2 - beta[-1]) < 1e-10, "OLS crosscheck")
    return dict(p=p, beta=beta[-1], se=se, corr=r, lead_gap=best - abs(r),
                ties=int(np.sum(best - abs(corr) < 1e-12)), qr_p_err=abs(p2 / p - 1),
                qr_beta_err=abs(b2 - beta[-1]))


def source_pairs(a, chrom, chunk, feature):
    """Use the original unrounded pair data, including every competitor for this feature."""
    file = a / "nominal" / PANEL / f"{PANEL}.part{chunk:03d}.cis_qtl_pairs.{chrom}.parquet"
    cols = ["phenotype_id", "variant_id", "pval_nominal", "slope", "slope_se", "af", "start_distance"]
    parts = []
    for batch in pq.ParquetFile(file).iter_batches(batch_size=100000, columns=cols, use_threads=False):
        part = batch.filter(pc.equal(batch.column(0), feature))
        if part.num_rows:
            parts.append(part.to_pandas(use_threads=False))
    require(len(parts) > 0, "nominal source partition")
    return pd.concat(parts).set_index("variant_id", verify_integrity=True)


def indexed_row(a, key, feature):
    c, site, ref, alt = key.split(":")
    region = f"{c[3:]}:{site}-{site}"
    path = a / "01-coloc-ready" / f"{PANEL}.GRCh38.tsv.gz"
    lines = subprocess.check_output(["tabix", str(path), region], text=True,
                                    stderr=subprocess.DEVNULL).splitlines()
    hits = [r for r in (line.split("\t") for line in lines) if len(r) == 21 and r[5] == feature and r[16] == key]
    require(len(hits) == 1, "index hit count")
    row = hits[0]
    require(row[:5] == [c[3:], site, key[3:], alt, ref] and row[8] == "sqtl" and int(row[14]) == N,
            "indexed allele order or panel")
    return row


def precision_replay(raw_p, feature_p, r64):
    """Infer a float32 correlation solely from the full nominal P and predict the other path."""
    # A two-sided t probability is I_(1-r^2)(df/2, 1/2). Never fit to feature_p.
    mag = np.sqrt(1 - special.betaincinv(DF / 2, .5, raw_p))
    r32 = np.array(mag, dtype=np.float32)
    r = float(r32)
    t_nom = r * np.sqrt(DF / (1 - r * r))        # cis.py 27,34: promoted before squaring
    r2 = r32 * r32                              # cis.py 566,594 and core.py 340-341
    t_feature = np.sqrt(DF * r2 / (1 - r2))
    require(r2.dtype == t_feature.dtype == np.float32, "feature path precision")
    p_nom = 2 * stats.t.cdf(-t_nom, DF)
    p_feature = 2 * stats.t.cdf(-t_feature, DF)
    return dict(nominal_replay=abs(p_nom / raw_p - 1), feature_replay=abs(p_feature / feature_p - 1),
                inferred_corr_error=abs(abs(r64) - r),
                corr_float32_steps=abs(abs(r64) - r) / float(np.spacing(r32)))


def compare(a, r, manifest, samples, design, target, feature, result, minimum, cutoff):
    chrom, center, chunk, y = target
    key = result.variant_id
    require(key.split(":")[0] == chrom and int(key.split(":")[1]) - center == result.start_distance,
            "coordinate mismatch")
    names, g, af = window(r, manifest, samples, chrom, center)
    require(len(names) == result.num_var and key in names, "tested count or missing lead")
    lead = names.get_loc(key)
    fit = fit64(design, g, y, lead)
    pairs = source_pairs(a, chrom, chunk, feature)
    require(len(pairs) == len(names) and set(pairs.index) == set(names), "variant membership")
    require(pairs.pval_nominal.between(0, 1, inclusive="right").all(), "nominal probabilities")
    raw = pairs.loc[key]
    indexed = indexed_row(a, key, feature)
    require(raw.start_distance == result.start_distance == int(indexed[19]), "lead distances")
    require(raw.pval_nominal == pairs.pval_nominal.min() and
            float("%.6g" % raw.pval_nominal) == minimum.min_p == float(indexed[12]) and
            float("%.6g" % raw.slope) == float(indexed[9]), "export correspondence")
    require(0 < cutoff < 1 and (result.pval_nominal < cutoff) == (result.qval < .05), "cutoff scale")
    diagnosis = precision_replay(raw.pval_nominal, result.pval_nominal, fit["corr"])
    ps = [raw.pval_nominal, result.pval_nominal, minimum.min_p, fit["p"]]
    slopes = [raw.slope, result.slope, fit["beta"]]
    return dict(**fit, **diagnosis, tested=len(names), p_nominal=raw.pval_nominal,
                p_feature=result.pval_nominal, p_export=minimum.min_p,
                raw_feature_error=abs(raw.pval_nominal / result.pval_nominal - 1),
                export_feature_error=abs(minimum.min_p / result.pval_nominal - 1),
                nominal_vs_ols=raw.pval_nominal / fit["p"] - 1,
                feature_vs_ols=result.pval_nominal / fit["p"] - 1,
                export_vs_ols=minimum.min_p / fit["p"] - 1,
                af_error=max(abs(raw.af - af[lead]), abs(result.af - af[lead])),
                slope_error=max(abs(b - fit["beta"]) for b in slopes),
                slope_signs_agree=len(set(np.sign(slopes))) == 1,
                stored_slopes_equal=raw.slope == result.slope,
                se_error=max(abs(x - fit["se"]) for x in [raw.slope_se, result.slope_se]),
                significant=result.qval < .05, cutoff_agreement=len({p < cutoff for p in ps}) == 1)


def check_chromosome_probes(a, f):
    """Exercise the same indexed checks that follow the failing gate, without marking any stage."""
    passed = 0
    for c in range(1, 23):
        hit = f[f.variant_id.str.startswith(f"chr{c}:")].iloc[0]
        row = indexed_row(a, hit.variant_id, hit.name)
        passed += int(abs(float(row[12]) / hit.pval_nominal - 1) < TOL
                      and abs(float(row[9]) - hit.slope) < .001 and int(row[19]) == hit.start_distance)
    return passed


def scalar(value):
    if isinstance(value, np.generic):
        return value.item()
    raise TypeError("non-scalar result")


def main():
    require("SLURM_JOB_ID" in os.environ, "compute node required")
    a = Path(os.environ["A"])
    r = Path(os.environ["R"])
    require(a == Path(os.environ["WEN_SCRATCH"]) / "wen_splice_auto_21caxvgV" and
            r.name == "release-3.0-GRCh38" and not Path.cwd().is_relative_to(a), "work paths")
    pa.set_cpu_count(1)
    pa.set_io_thread_count(1)
    recorded = json.loads((a / "checks/versions.json").read_text())
    versions = {name: version(name) for name in ("numpy", "scipy", "pandas", "pyarrow", "pgenlib", "tensorqtl")}
    require(all(v == recorded[k] for k, v in versions.items()), "environment version drift")
    manifest = {}
    for line in (r / "MD5SUMS.txt").read_text().splitlines():
        if "00_restricted/genotypes/mixed/" in line:
            code, name = line.split(maxsplit=1)
            manifest[name] = code
    f, exceptions, cuts, error = callers(a)
    samples, design, rows = panel_data(a, r, exceptions.index)
    fits = []
    for i in exceptions.index:
        fits.append(compare(a, r, manifest, samples, design, rows[i], i, f.loc[i], exceptions.loc[i], cuts.loc[i]))
        print("Checked association", len(fits))
    # Keep individual association estimates on the compute system. No keys or sample information in either output.
    Path("estimates.json").open("x").write(json.dumps(fits, default=scalar, allow_nan=False, indent=2) + "\n")
    maxima = ["qr_p_err", "qr_beta_err", "lead_gap", "nominal_replay", "feature_replay",
              "inferred_corr_error", "corr_float32_steps", "raw_feature_error", "export_feature_error",
              "nominal_vs_ols", "feature_vs_ols", "export_vs_ols", "af_error", "slope_error", "se_error"]
    result = dict(job=int(os.environ["SLURM_JOB_ID"]), script_sha256=digest(Path(__file__)),
                  versions=versions, panel=PANEL, samples=N, covariates=NCOV, df=DF,
                  tested_features=len(f), passed_original=int((error <= TOL).sum()), flagged=len(fits),
                  max_other_error=error[error <= TOL].max(), original_tolerance=TOL,
                  window_variants_total=sum(item["tested"] for item in fits),
                  matched_ols_leads=sum(item["lead_gap"] < 1e-12 for item in fits),
                  unique_ols_leads=sum(item["lead_gap"] < 1e-12 and item["ties"] == 1 for item in fits),
                  same_sign=sum(item["slope_signs_agree"] for item in fits),
                  equal_stored_slopes=sum(item["stored_slopes_equal"] for item in fits),
                  calls_unchanged=sum(item["cutoff_agreement"] for item in fits),
                  significant=sum(item["significant"] for item in fits),
                  chromosome_probes_passed=check_chromosome_probes(a, f),
                  max_abs={k:max(abs(item[k]) for item in fits) for k in maxima},
                  # Anonymous relative errors, ordered by the original discrepancy.
                  comparisons=[{k:item[k] for k in ("export_feature_error", "nominal_vs_ols",
                               "feature_vs_ols", "export_vs_ols", "slope_error", "qr_p_err",
                               "nominal_replay", "feature_replay")} for item in fits])
    with Path("aggregate.json").open("x") as handle:
        json.dump(result, handle, default=scalar, allow_nan=False, indent=2)
        handle.write("\n")
    print("Diagnostic finished")


if __name__ == "__main__":
    main()
