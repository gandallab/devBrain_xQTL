"""Validate only the existing mixed table for 21caxvgV. All writes stay in a private validation directory."""
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy.stats import norm

import diagnose as d
from diagnose import require

PANEL = "sqtl_mixed"
REFERENCE = "b86facb9b670c643eccbb6fafb203ca783bcd831c6773e72ffb47bf6a7b1974f"
DIAGNOSE = "0a64079dad2fa6377460c1ceb070a17b3f32c8bf8bd3050d4967c07b8cd7725f"
TOL = 6e-5
COLUMNS = ["variant_id", "num_var", "start_distance", "af", "slope", "slope_se", "pval_nominal"]


def prior():
    CPU = Path(os.environ["WEN_SCRATCH"]) / "wen_mixed_precision_xPjncfg8"
    # Compare the archival code and this path-adjusted copy with their respective fingerprints.
    require(d.digest(CPU / "diagnose.py") == DIAGNOSE, "archived diagnostic code")
    require(d.digest(Path(d.__file__)) == "17f7170f83cd0228401b8e8a190684369bbad11ddcaa574e95c3be659e4aea33", "public diagnostic code")
    require(d.digest(CPU / "aggregate.json") == REFERENCE, "previous CPU result")
    report = json.loads((CPU / "aggregate.json").read_text())
    require(report["job"] == 29338038 and report["panel"] == PANEL == d.PANEL
            and report["original_tolerance"] == TOL == d.TOL, "scope")
    require(all(d.version(k) == v for k, v in report["versions"].items()), "software versions")
    return report, json.loads((CPU / "estimates.json").read_text())


def identify(f, minima, errors, checkpoints, reference, estimates):
    """Resolve the two old estimates against independent pre-export permutation checkpoints."""
    require(len(estimates) == len(reference["comparisons"]) == len(minima) == 2, "exception count")
    require(errors.index.equals(f.index) and f.index.is_unique and len(f) == reference["tested_features"]
            and np.isfinite(errors).all() and errors.ge(0).all() and f.pval_nominal.between(0, 1, inclusive="right").all(),
            "feature coverage or P range")
    require(checkpoints.index.is_unique and set(checkpoints.index) == set(f.index), "checkpoint coverage")
    checkpoints = checkpoints.loc[f.index]
    for col in COLUMNS:
        require(np.array_equal(checkpoints[col].to_numpy(), f[col].to_numpy()), "feature checkpoint drift")
    selected = {}
    for old, fixed in zip(estimates, reference["comparisons"]):
        require(all(old[k] == value for k, value in fixed.items()), "prior diagnostic mismatch")
        ids = checkpoints.index[checkpoints.pval_nominal == old["p_feature"]]
        require(len(ids) == 1 and ids[0] not in selected and ids[0] in minima.index, "exception identity")
        key = ids[0]
        output = minima.loc[key]
        source = checkpoints.loc[key]
        chrom, pos, _, _ = source.variant_id.split(":")
        require(output.variant_id_of_min_p == source.variant_id and output.min_p == old["p_export"]
                and int(output.chrom) == int(chrom.removeprefix("chr")) and int(output.pos_hg38_of_min_p) == int(pos)
                and old["tested"] == source.num_var and errors[key] == fixed["export_feature_error"],
                "different lead, value or location")
        selected[key] = old
    require(set(errors.index[errors > TOL]) == set(selected), "unexpected minimum P exception")
    rest = errors.drop(index=list(selected))
    require(len(rest) == reference["passed_original"] and rest.max() == reference["max_other_error"]
            and rest.le(TOL).all(), "ordinary minimum P comparison")
    return selected


def certify(fit, old):
    """Require actual double-precision and float32 results, not just the same number of exceptions."""
    require(all(np.isfinite(x) for x in fit.values()), "nonfinite evidence")
    require(all(fit[k] == old[k] for k in ("p_nominal", "p_feature", "p_export", "tested")),
            "observed P or number tested changed")
    require(fit["nominal_replay"] == fit["feature_replay"] == 0 and 0 <= fit["corr_float32_steps"] <= 1,
            "precision replay")
    require(fit["ties"] == 1 and fit["lead_gap"] == 0 and fit["slope_signs_agree"]
            and fit["stored_slopes_equal"], "lead, sign or slope")
    require(fit["cutoff_agreement"] and fit["significant"] == old["significant"] == True, "significance")
    require(fit["qr_p_err"] < 1e-9 and fit["qr_beta_err"] < 1e-10
            and abs(fit["p"] / old["p"] - 1) < 1e-9 and abs(fit["beta"] - old["beta"]) < 1e-10
            and abs(fit["se"] - old["se"]) < 1e-10, "independent fits")
    require(max(fit["af_error"], fit["slope_error"], fit["se_error"]) <= 1e-6, "allele frequency or effect")


def indexed_values(row, hit, fit):
    # The exported SE is normal-equivalent, unlike the original regression SE.
    p = fit["p_nominal"]
    z = np.sign(hit.slope) * norm.isf(max(p, 1e-300) / 2)
    require(row[20] == "TRUE" and float(row[12]) == fit["p_export"]
            and float(row[9]) == float("%.6g" % hit.slope)
            and float(row[10]) == float("%.6g" % abs(hit.slope / z))
            and float(row[11]) == float("%.5g" % z)
            and float(row[13]) == np.round(min(hit.af, 1 - hit.af), 5), "indexed lead values")


def check_base(a, r, f, errors):
    stats = d.table(a / "coloc_ready" / PANEL / "build_log.tsv", header=None, index_col=0).iloc[:, 0]
    meta = d.table(r / "02-annotation/panels.tsv", index_col="panel").loc[PANEL]
    counts = json.loads((a / "checks" / (PANEL + ".fits.json")).read_text())
    require(stats.index.is_unique and stats["panel"] == PANEL and stats["genotype_set"] == "mixed"
            and int(stats["N"]) == meta.N == d.N and int(stats["features"]) == len(f)
            and int(stats["rows_in"]) == int(stats["rows_out"]) == meta.coloc_ready_rows
            == counts["nominal_pairs"] == f.num_var.sum() and int(stats["rows_no_variant_annotation"]) == 0,
            "conversion totals")
    table = a / "01-coloc-ready" / f"{PANEL}.GRCh38.tsv.gz"
    require(table.stat().st_size == int(stats["bytes"]) and Path(str(table) + ".tbi").stat().st_size > 0,
            "indexed output")
    chromosomes = subprocess.check_output(["tabix", "-l", str(table)], text=True).splitlines()
    require(chromosomes == [str(i) for i in range(1, 23)], "chromosome index")
    passed = d.check_chromosome_probes(a, f)
    require(passed == 22, "ordinary chromosome lead checks")
    # Match the five production fields, retaining the real maximum including the exceptions.
    return dict(output_rows=int(stats["rows_out"]), unusable=int(stats["rows_se_not_finite"]),
                no_gene=int(stats["rows_feature_unannotated"]), max_relative_min_p_error=float(errors.max()),
                chromosome_leads_checked=passed)


def check_targets(a, r, f, minima, cuts, selected):
    sys.path.insert(0, str(a / "code"))
    from verify_perm import nominal_threshold

    manifest = {}
    for line in (r / "MD5SUMS.txt").read_text().splitlines():
        if "00_restricted/genotypes/mixed/" in line:
            checksum, name = line.split(maxsplit=1)
            manifest[name] = checksum
    samples, design, data = d.panel_data(a, r, selected)
    results = []
    for key, old in selected.items():
        hit = f.loc[key]
        nominal = nominal_threshold(np.array([hit.pval_nominal_threshold]), np.array([hit.true_df]), d.DF)[0]
        require(np.isclose(nominal, cuts[key], rtol=1e-12, atol=0) and 0 <= hit.qval < .05
                and 0 <= hit.pval_true_df < hit.pval_nominal_threshold < 1, "threshold scales")
        fit = d.compare(a, r, manifest, samples, design, data[key], key, hit, minima.loc[key], cuts[key])
        certify(fit, old)
        indexed_values(d.indexed_row(a, hit.variant_id, key), hit, fit)
        results.append(fit)
    return results


def source_files():
    """The 17 original panel files plus the separately emitted table statistics make 18."""
    p = PANEL
    for name in ("samples.txt", "covariates.tsv", "pheno.bed.gz", "groups.tsv", "manifest_row.tsv"):
        yield Path("inputs") / p / name
    for kind in ("feature", "group"):
        for suffix in ("cis_perm.tsv.gz", "cutoffs.tsv.gz"):
            yield Path("perm") / p / f"{p}.{kind}.{suffix}"
    yield Path("finemap") / p / f"{p}.cis_independent_qtl.tsv.gz"
    yield Path("finemap_exact") / p / f"{p}.susie_cs.tsv.gz"
    for name in (f"{p}.GRCh38.tsv.gz", f"{p}.GRCh38.tsv.gz.tbi", f"feature_min_p.{p}.tsv.gz"):
        yield Path("01-coloc-ready") / name
    for stage in ("permutation", "fits"):
        yield Path("checks") / f"{p}.{stage}.json"
    yield Path("coloc_ready") / p / "build_log.tsv"


def snapshot(files):
    state = {}
    for path in files:
        require(path.resolve() == path and path.is_file(), "unsafe or missing input")
        info = path.stat()
        state[path] = (info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns)
    return state


def write_json(path, obj):
    with path.open("x") as handle:
        json.dump(obj, handle, default=d.scalar, allow_nan=False, indent=2)
        handle.write("\n")


def main():
    a = Path(os.environ["A"])
    r = Path(os.environ["R"])
    require(os.environ.get("SLURM_JOB_ID") and a == Path(os.environ["WEN_SCRATCH"]) / "wen_splice_auto_21caxvgV" and
            r == Path(os.environ["WEN_ROOT"]) / "release-3.0-GRCh38"
            and Path.cwd().parent == a.parent and Path.cwd().name.startswith("wen_validate_mixed_"),
            "invalid run or work directory")
    ledger = dict(line.split() for line in (a / "jobs.tsv").read_text().splitlines())
    require(ledger["map"] == "29136159" and ledger["tables"] == "29136161"
            and ledger["finish"] == "29136162", "run ledger")
    d.pa.set_cpu_count(1)
    d.pa.set_io_thread_count(1)
    source = sorted(source_files())
    require(len(set(source)) == len(source) == 17, "source inventory")
    before = snapshot([a / name for name in source])
    ref, estimates = prior()
    f, minima, cuts, errors = d.callers(a)
    stats = check_base(a, r, f, errors)
    parts = [pd.read_parquet(a / "perm" / PANEL / f"feature.chr{c}.parquet", use_threads=False)
             for c in range(1, 23)]
    checkpoints = pd.concat(parts).dropna(subset=["pval_beta"])
    selected = identify(f, minima, errors, checkpoints, ref, estimates)
    print("Verified checkpoint and exception identity")
    fits = check_targets(a, r, f, minima, cuts, selected)
    total = sum(x["tested"] for x in fits)
    require(total == ref["window_variants_total"], "window variant counts")
    print("Verified both associations and indexed rows")
    # Save a digest of the exact source bytes for a possible later copy. Never modify the run.
    manifest = Path("validated-sources.sha256")
    with manifest.open("x") as fh:
        for name in source:
            fh.write(f"{d.digest(a / name)}  {name}\n")
    require(snapshot(before) == before, "source changed during validation")
    report = dict(status="PASS", job=int(os.environ["SLURM_JOB_ID"]), run=a.name, panel=PANEL,
                  reference_job=ref["job"], reference_sha256=REFERENCE,
                  code_sha256=d.digest(Path(__file__)), sources_sha256=d.digest(manifest),
                  source_files=len(source), tested=len(f), ordinary_tolerance=TOL,
                  ordinary_pass=int((errors <= TOL).sum()), ordinary_max=float(errors[errors <= TOL].max()),
                  exceptions_verified=len(fits), window_pairs=total, table_stats=stats,
                  confirmed_unique_leads=sum(x["ties"] == 1 and x["lead_gap"] == 0 for x in fits),
                  unchanged_calls=sum(x["cutoff_agreement"] for x in fits),
                  indexed_exceptions_checked=len(fits),
                  max_abs={k:max(abs(x[k]) for x in fits) for k in (
                      "nominal_replay", "feature_replay", "corr_float32_steps", "slope_error",
                      "se_error", "af_error", "qr_p_err", "nominal_vs_ols", "feature_vs_ols")})
    write_json(Path(f"{PANEL}.tables.json"), stats)
    write_json(Path("validation.json"), report)
    print("Mixed-panel targeted validation passed")


if __name__ == "__main__":
    main()
