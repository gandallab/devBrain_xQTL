"""Independent scientific review of the 8-panel Release 3.1 splicing candidate.

Read-only against both the candidate ($CAND) and Release 3.0 ($REL).
The public copy omits locus-specific reports. Keep all working files private.
"""
import hashlib
import json
import os
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

PANELS = [
    "sqtl_mixed",
    "sqtl_eur",
    "sqtl_amr",
    "sqtl_afr",
    "sqtl_tri1",
    "sqtl_tri2",
    "sqtl_female",
    "sqtl_male",
]
EXPOSED_DIRECT = {"sqtl_mixed", "sqtl_eur", "sqtl_amr", "sqtl_tri1", "sqtl_female", "sqtl_male"}
CROSS_PAIRS = [
    ("sqtl_female", "sqtl_male"),
    ("sqtl_tri1", "sqtl_tri2"),
    ("sqtl_eur", "sqtl_amr"),
    ("sqtl_eur", "sqtl_afr"),
    ("sqtl_amr", "sqtl_afr"),
]


def read_tsv(path, **kw):
    return pd.read_table(path, keep_default_na=False, **kw)


def sha256_file(path):
    with path.open("rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


def storey_pi1(pvals, lam=0.5):
    p = np.asarray(pvals, dtype=np.float64)
    p = p[np.isfinite(p)]
    if len(p) == 0:
        return np.nan
    pi0 = min(1.0, float(np.mean(p > lam) / (1.0 - lam)))
    return float(1.0 - pi0)


def check_integrity(cand, rel, out_dir):
    """Independent integrity audit of candidate manifests, sample lists, and coloc-ready tables."""
    res = {}
    res["checks_complete_exists"] = (cand / "CHECKS_COMPLETE").is_file()
    res["checks_complete_text"] = (cand / "CHECKS_COMPLETE").read_text().strip() if res["checks_complete_exists"] else ""

    # Verify SHA256SUMS (all 186 non-50GB files hashed; 8 large .GRCh38.tsv.gz checked for size + .tbi)
    sha_lines = (cand / "SHA256SUMS").read_text().splitlines()
    res["sha256sums_entries"] = len(sha_lines)
    hashed_ok = 0
    hashed_fail = []
    large_tables_checked = {}
    for line in sha_lines:
        digest, relpath = line.split(None, 1)
        p = cand / relpath
        if not p.is_file():
            hashed_fail.append(f"MISSING:{relpath}")
            continue
        if relpath.startswith("01-coloc-ready/") and relpath.endswith(".GRCh38.tsv.gz"):
            panel = Path(relpath).name.split(".")[0]
            blog = read_tsv(cand / "checks" / f"{panel}.build_log.tsv", header=None, index_col=0).iloc[:, 0]
            expected_bytes = int(blog["bytes"])
            actual_bytes = p.stat().st_size
            tbi_ok = Path(str(p) + ".tbi").is_file() and Path(str(p) + ".tbi").stat().st_size > 0
            large_tables_checked[panel] = dict(
                bytes_match=(actual_bytes == expected_bytes),
                actual_bytes=actual_bytes,
                tbi_ok=tbi_ok,
                sha_recorded=digest,
            )
            if actual_bytes != expected_bytes or not tbi_ok:
                hashed_fail.append(f"SIZE_OR_TBI:{relpath}")
        else:
            if sha256_file(p) == digest:
                hashed_ok += 1
            else:
                hashed_fail.append(f"HASH:{relpath}")
    res["small_files_hashed_ok"] = hashed_ok
    res["large_tables_checked"] = large_tables_checked
    res["integrity_failures"] = hashed_fail

    # Check mixed-precision-validation archive
    mpv_sha = cand / "mixed-precision-validation" / "SHA256SUMS"
    mpv_ok = 0
    mpv_fail = []
    if mpv_sha.is_file():
        for line in mpv_sha.read_text().splitlines():
            digest, fname = line.split(None, 1)
            fp = cand / "mixed-precision-validation" / fname
            if fp.is_file() and sha256_file(fp) == digest:
                mpv_ok += 1
            else:
                mpv_fail.append(fname)
    res["mixed_validation_archive_ok"] = mpv_ok
    res["mixed_validation_archive_fail"] = mpv_fail

    # Confirm all 8 panel sample lists match Release 3.0 byte-for-byte
    sample_matches = {}
    for panel in PANELS:
        c_samp = (cand / "00_restricted/panel_inputs" / panel / "samples.txt").read_bytes()
        r_samp = (rel / "00_restricted/panel_inputs" / panel / "samples.txt").read_bytes()
        sample_matches[panel] = (c_samp == r_samp)
    res["sample_lists_identical_to_r3"] = sample_matches

    # Independent random tabix spot-checks (80 features/panel = 640 queries) + cutoff scale checks
    rng = np.random.default_rng(20261221)
    panels_meta = read_tsv(rel / "02-annotation/panels.tsv", index_col="panel")
    tabix_summary = {}
    for panel in PANELS:
        f = read_tsv(
            cand / "04-qtl-results" / panel / f"{panel}.feature.cis_perm.tsv.gz",
            index_col="phenotype_id",
            float_precision="round_trip",
        )
        g = read_tsv(
            cand / "04-qtl-results" / panel / f"{panel}.group.cis_perm.tsv.gz",
            index_col="group_id",
            float_precision="round_trip",
        )
        fcut = read_tsv(cand / "thresholds" / f"{panel}.feature.cutoffs.tsv.gz", index_col=0, float_precision="round_trip")
        gcut = read_tsv(cand / "thresholds" / f"{panel}.group.cutoffs.tsv.gz", index_col=0, float_precision="round_trip")
        f_scale_ok = bool(
            np.array_equal(f.qval < 0.05, f.pval_nominal < fcut.loc[f.index, "nominal_p_cutoff"])
            and np.array_equal(f.qval < 0.05, f.pval_true_df < f.pval_nominal_threshold)
        )
        g_scale_ok = bool(
            np.array_equal(g.qval < 0.05, g.pval_nominal < gcut.loc[g.index, "nominal_p_cutoff"])
            and np.array_equal(g.qval < 0.05, g.pval_true_df < g.pval_nominal_threshold)
        )

        # Sample 40 significant + 40 non-significant features
        sig_ids = f.index[f.qval < 0.05].to_numpy()
        ns_ids = f.index[f.qval >= 0.05].to_numpy()
        picks = np.concatenate([
            rng.choice(sig_ids, size=min(40, len(sig_ids)), replace=False),
            rng.choice(ns_ids, size=min(40, len(ns_ids)), replace=False),
        ])
        table_path = cand / "01-coloc-ready" / f"{panel}.GRCh38.tsv.gz"
        expected_n = int(panels_meta.loc[panel, "N"])
        n_ok = 0
        n_fail = 0
        max_rel_p = 0.0
        max_abs_beta = 0.0
        for fid in picks:
            hit = f.loc[fid]
            vid = hit.variant_id
            chrom_s, pos_s, ref, alt = vid.split(":")
            chrom = chrom_s.removeprefix("chr")
            out = subprocess.check_output(
                ["tabix", str(table_path), f"{chrom}:{pos_s}-{pos_s}"], text=True
            ).splitlines()
            matches = [r.split("\t") for r in out if r.split("\t")[5] == fid and r.split("\t")[16] == vid]
            if len(matches) != 1:
                n_fail += 1
                continue
            r = matches[0]
            rel_p = abs(float(r[12]) / float(hit.pval_nominal) - 1.0)
            abs_b = abs(float(r[9]) - float(hit.slope))
            max_rel_p = max(max_rel_p, rel_p)
            max_abs_beta = max(max_abs_beta, abs_b)
            ok = (
                len(r) == 21
                and r[0] == chrom
                and r[1] == pos_s
                and r[3] == alt
                and r[4] == ref
                and r[8] == "sqtl"
                and int(r[14]) == expected_n
                and int(r[19]) == int(hit.start_distance)
                and rel_p <= 6.5e-5
                and abs_b < 1e-3
                and r[20] in ("TRUE", "FALSE")
            )
            if ok:
                n_ok += 1
            else:
                n_fail += 1
        tabix_summary[panel] = dict(
            feature_cutoff_scale_ok=f_scale_ok,
            group_cutoff_scale_ok=g_scale_ok,
            spotcheck_ok=n_ok,
            spotcheck_fail=n_fail,
            spotcheck_max_rel_p=max_rel_p,
            spotcheck_max_abs_beta=max_abs_beta,
        )
    res["tabix_and_thresholds"] = tabix_summary
    (out_dir / "integrity.json").write_text(json.dumps(res, indent=2) + "\n")
    return res


def require_integrity(report):
    """Keep the audit record on failure, but do not publish comparison tables."""
    panels = set(PANELS)
    failures = []
    large = report["large_tables_checked"]
    if (not report["checks_complete_exists"] or not report["checks_complete_text"]
            or report["sha256sums_entries"] != 194
            or report["small_files_hashed_ok"] != 186 or report["integrity_failures"]
            or set(large) != panels or not all(r["bytes_match"] and r["tbi_ok"] for r in large.values())):
        failures.append("candidate inventory")
    if report["mixed_validation_archive_ok"] != 12 or report["mixed_validation_archive_fail"]:
        failures.append("precision archive")
    samples = report["sample_lists_identical_to_r3"]
    if set(samples) != panels or not all(samples.values()):
        failures.append("panel sample lists")
    checks = report["tabix_and_thresholds"]
    if set(checks) != panels or not all(
        row["feature_cutoff_scale_ok"] and row["group_cutoff_scale_ok"]
        and row["spotcheck_ok"] == 80 and row["spotcheck_fail"] == 0
        for row in checks.values()
    ):
        failures.append("significance cutoffs or indexed lookups")
    if failures:
        raise RuntimeError("Review stopped. See integrity.json for " + ", ".join(failures))


def compute_changed_lead_ld(cand, rel, panel, genotype_set, changed_df):
    """Exact in-sample dosage r^2 between Release 3.0 lead and candidate lead for changed leads."""
    import pgenlib

    if len(changed_df) == 0:
        return pd.Series(dtype=np.float64)

    samples = (cand / "00_restricted/panel_inputs" / panel / "samples.txt").read_text().splitlines()
    # Group pairs by chromosome
    by_chr = defaultdict(list)
    for fid, row in changed_df.iterrows():
        c1 = row["orig_variant_id"].split(":")[0]
        c2 = row["cand_variant_id"].split(":")[0]
        assert c1 == c2, f"cross-chr lead change {fid}: {c1} vs {c2}"
        by_chr[c1].append((fid, row["orig_variant_id"], row["cand_variant_id"]))

    r2_out = {}
    for chrom, items in sorted(by_chr.items()):
        base = rel / "00_restricted/genotypes" / genotype_set / chrom
        ids = pd.Index(read_tsv(base.with_suffix(".psam"), dtype=str)["#IID"])
        s_idx = ids.get_indexer(samples)
        assert (s_idx >= 0).all()

        wanted = set()
        for _, v1, v2 in items:
            wanted.add(v1)
            wanted.add(v2)

        # Map variant_id -> row ordinal in .pvar (skipping header/meta # lines)
        v_ord = {}
        with base.with_suffix(".pvar").open() as fh:
            idx = 0
            for line in fh:
                if line.startswith("#"):
                    continue
                vid = line.split("\t", 4)[2]
                if vid in wanted:
                    v_ord[vid] = idx
                idx += 1

        # Read dosages for needed variants using read_dosages_range (matches diagnose.py)
        dosages = {}
        raw_n = len(ids)
        buf2d = np.empty((1, raw_n), dtype=np.float64)
        with pgenlib.PgenReader(bytes(base.with_suffix(".pgen"))) as reader:
            for vid, vidx in v_ord.items():
                reader.read_dosages_range(vidx, vidx + 1, buf2d, allele_idx=1)
                dosages[vid] = buf2d[0, s_idx].copy()

        for fid, v1, v2 in items:
            g1 = dosages.get(v1)
            g2 = dosages.get(v2)
            if g1 is None or g2 is None:
                r2_out[fid] = np.nan
                continue
            g1c = g1 - g1.mean()
            g2c = g2 - g2.mean()
            denom = np.linalg.norm(g1c) * np.linalg.norm(g2c)
            if denom <= 0:
                r2_out[fid] = np.nan
            else:
                r = float(np.dot(g1c, g2c) / denom)
                r2_out[fid] = r * r

    return pd.Series(r2_out, dtype=np.float64)


def compare_susie_and_cond(cand, rel, panel):
    """Compare Release 3.0 vs candidate conditional signals and SuSiE credible sets."""
    c_ind = read_tsv(cand / "04-qtl-results" / panel / f"{panel}.cis_independent_qtl.tsv.gz")
    r_ind = read_tsv(rel / "04-qtl-results" / panel / f"{panel}.cis_independent_qtl.tsv.gz")
    c_su = read_tsv(cand / "04-qtl-results" / panel / f"{panel}.susie_cs.tsv.gz")
    r_su = read_tsv(rel / "04-qtl-results" / panel / f"{panel}.susie_cs.tsv.gz")

    def ind_stats(df, pref):
        cnt = df.groupby("phenotype_id").size()
        return {
            f"{pref}_cond_signals": int(len(df)),
            f"{pref}_cond_features": int(len(cnt)),
            f"{pref}_cond_multi_features": int((cnt >= 2).sum()),
            f"{pref}_cond_max_rank": int(df["rank"].max()) if len(df) else 0,
        }

    def cs_summary(df):
        if len(df) == 0:
            return pd.DataFrame(columns=["phenotype_id", "cs_id", "cs_size", "min_abs_corr", "cs_min_r2", "top_var", "vars"])
        # Pick top-PIP variant per (phenotype_id, cs_id)
        df_sorted = df.sort_values(["phenotype_id", "cs_id", "pip"], ascending=[True, True, False])
        first = df_sorted.groupby(["phenotype_id", "cs_id"], sort=False).first().reset_index()
        vsets = df.groupby(["phenotype_id", "cs_id"])["variant_id"].agg(frozenset).reset_index(name="vars")
        return first[["phenotype_id", "cs_id", "cs_size", "min_abs_corr", "cs_min_r2", "variant_id"]].rename(
            columns={"variant_id": "top_var"}
        ).merge(vsets, on=["phenotype_id", "cs_id"])

    c_cs = cs_summary(c_su)
    r_cs = cs_summary(r_su)

    # CS-level overlap for Release 3.0 CS vs Candidate CS
    cand_by_feat = defaultdict(list)
    for row in c_cs.itertuples(index=False):
        cand_by_feat[row.phenotype_id].append((row.top_var, row.vars))

    n_r_cs = len(r_cs)
    n_same_top = 0
    n_any_overlap = 0
    n_jaccard_50 = 0
    n_feat_in_both_cs = 0
    for row in r_cs.itertuples(index=False):
        cl = cand_by_feat.get(row.phenotype_id)
        if not cl:
            continue
        n_feat_in_both_cs += 1
        if any(tv == row.top_var for tv, _ in cl):
            n_same_top += 1
        best_j = 0.0
        any_ov = False
        for _, vs in cl:
            inter = len(row.vars & vs)
            if inter > 0:
                any_ov = True
                j = inter / len(row.vars | vs)
                if j > best_j:
                    best_j = j
        if any_ov:
            n_any_overlap += 1
        if best_j >= 0.5:
            n_jaccard_50 += 1

    r_feats = set(r_cs["phenotype_id"])
    c_feats = set(c_cs["phenotype_id"])

    out = {"panel": panel}
    out.update(ind_stats(r_ind, "r3"))
    out.update(ind_stats(c_ind, "cand"))
    out.update({
        "r3_susie_cs": int(len(r_cs)),
        "cand_susie_cs": int(len(c_cs)),
        "delta_susie_cs": int(len(c_cs) - len(r_cs)),
        "r3_susie_features": int(len(r_feats)),
        "cand_susie_features": int(len(c_feats)),
        "susie_features_lost": int(len(r_feats - c_feats)),
        "susie_features_gained": int(len(c_feats - r_feats)),
        "r3_susie_multi_cs_features": int((r_cs.groupby("phenotype_id").size() >= 2).sum()),
        "cand_susie_multi_cs_features": int((c_cs.groupby("phenotype_id").size() >= 2).sum()),
        "r3_median_cs_size": float(r_cs["cs_size"].median()),
        "cand_median_cs_size": float(c_cs["cs_size"].median()),
        "r3_1snp_cs": int((r_cs["cs_size"] == 1).sum()),
        "cand_1snp_cs": int((c_cs["cs_size"] == 1).sum()),
        "r3_pip_ge_0.5": int((r_su["pip"] >= 0.5).sum()),
        "cand_pip_ge_0.5": int((c_su["pip"] >= 0.5).sum()),
        "r3_pip_ge_0.9": int((r_su["pip"] >= 0.9).sum()),
        "cand_pip_ge_0.9": int((c_su["pip"] >= 0.9).sum()),
        "r3_cs_min_r2_lt_0.5": int((r_cs["cs_min_r2"] < 0.5).sum()),
        "cand_cs_min_r2_lt_0.5": int((c_cs["cs_min_r2"] < 0.5).sum()),
        "r3_median_min_abs_corr": float(r_cs["min_abs_corr"].median()),
        "cand_median_min_abs_corr": float(c_cs["min_abs_corr"].median()),
        "r3_cs_in_shared_cs_features": int(n_feat_in_both_cs),
        "r3_cs_any_overlap_frac": float(n_any_overlap / n_r_cs) if n_r_cs else np.nan,
        "r3_cs_jaccard_ge_0.5_frac": float(n_jaccard_50 / n_r_cs) if n_r_cs else np.nan,
        "r3_cs_same_top_pip_frac": float(n_same_top / n_r_cs) if n_r_cs else np.nan,
    })
    return out


def cross_panel_replication(tables_by_build):
    """Compare disjoint-cohort replication in Release 3.0 vs candidate."""
    rows = []
    for build_name, panel_dfs in tables_by_build.items():
        for p1, p2 in CROSS_PAIRS:
            f1 = panel_dfs[p1]
            f2 = panel_dfs[p2]
            common = f1.index.intersection(f2.index)
            f1c = f1.loc[common]
            f2c = f2.loc[common]
            for src_name, dst_name, a, b in [(p1, p2, f1c, f2c), (p2, p1, f2c, f1c)]:
                sig_a = a["qval"] < 0.05
                n_sig_a = int(sig_a.sum())
                rep_b = int((sig_a & (b["qval"] < 0.05)).sum())
                pi1_b = storey_pi1(b.loc[sig_a, "pval_beta"])
                both_same_lead = sig_a & (b["qval"] < 0.05) & (a["variant_id"] == b["variant_id"])
                n_sl = int(both_same_lead.sum())
                if n_sl >= 3:
                    s1 = a.loc[both_same_lead, "slope"].to_numpy()
                    s2 = b.loc[both_same_lead, "slope"].to_numpy()
                    r_slope = float(np.corrcoef(s1, s2)[0, 1])
                    sign_conc = float(np.mean(s1 * s2 > 0))
                else:
                    r_slope = np.nan
                    sign_conc = np.nan
                rows.append(dict(
                    build=build_name,
                    discovery_panel=src_name,
                    replication_panel=dst_name,
                    n_discovery_q05=n_sig_a,
                    n_replicated_q05=rep_b,
                    replication_rate=rep_b / n_sig_a if n_sig_a else np.nan,
                    pi1_in_replication=pi1_b,
                    n_shared_same_lead=n_sl,
                    same_lead_slope_r=r_slope,
                    same_lead_sign_concordance=sign_conc,
                ))
    return pd.DataFrame(rows)


def main():
    cand = Path(os.environ["CAND"])
    rel = Path(os.environ["REL"])
    out_dir = Path(os.environ["REVIEW_OUT"])
    out_dir.mkdir(mode=0o700, parents=True, exist_ok=True)
    if any(out_dir.iterdir()):
        raise RuntimeError("Use a new or empty REVIEW_OUT directory.")

    print("1. Running independent integrity & tabix audit...")
    integrity = check_integrity(cand, rel, out_dir)
    require_integrity(integrity)
    print(
        "Integrity:",
        integrity["small_files_hashed_ok"],
        "small files OK,",
        len(integrity["integrity_failures"]),
        "failures",
    )

    panels_meta = read_tsv(rel / "02-annotation/panels.tsv", index_col="panel")

    discovery_rows = []
    chr_rows = []
    lead_rows = []
    finemap_rows = []
    r3_features_cache = {}
    cand_features_cache = {}

    for panel in PANELS:
        print(f"2. Reviewing {panel}...")
        gset = str(panels_meta.loc[panel, "genotype_set"])

        c_f = read_tsv(
            cand / "04-qtl-results" / panel / f"{panel}.feature.cis_perm.tsv.gz",
            index_col="phenotype_id",
            float_precision="round_trip",
        )
        r_f = read_tsv(
            rel / "04-qtl-results" / panel / f"{panel}.feature.cis_perm.tsv.gz",
            index_col="phenotype_id",
            float_precision="round_trip",
        ).loc[c_f.index]

        c_g = read_tsv(
            cand / "04-qtl-results" / panel / f"{panel}.group.cis_perm.tsv.gz",
            index_col="group_id",
            float_precision="round_trip",
        )
        r_g = read_tsv(
            rel / "04-qtl-results" / panel / f"{panel}.group.cis_perm.tsv.gz",
            index_col="group_id",
            float_precision="round_trip",
        ).loc[c_g.index]

        r3_features_cache[panel] = r_f[["variant_id", "slope", "pval_beta", "qval"]]
        cand_features_cache[panel] = c_f[["variant_id", "slope", "pval_beta", "qval"]]

        # Discovery & calibration (feature + group)
        for mode, rf, cf in [("feature", r_f, c_f), ("group", r_g, c_g)]:
            old = rf["qval"] < 0.05
            new = cf["qval"] < 0.05
            lost = old & ~new
            gained = ~old & new
            inter = int((old & new).sum())
            union = int((old | new).sum())

            # Boundary vs deep flips
            lost_near = int((lost & (rf["qval"] >= 0.02)).sum())
            lost_deep_q01 = int((lost & (rf["qval"] < 0.01)).sum())
            gained_near = int((gained & (rf["qval"] <= 0.10)).sum())
            gained_deep_q20 = int((gained & (rf["qval"] > 0.20)).sum())
            dlogp = np.abs(np.log10(np.clip(cf["pval_nominal"], 1e-300, 1.0) / np.clip(rf["pval_nominal"], 1e-300, 1.0)))

            discovery_rows.append(dict(
                panel=panel,
                exposure="direct" if panel in EXPOSED_DIRECT else "indirect",
                mode=mode,
                tested=int(len(cf)),
                r3_q05=int(old.sum()),
                cand_q05=int(new.sum()),
                net_delta=int(new.sum() - old.sum()),
                net_pct=float(100.0 * (new.sum() - old.sum()) / old.sum()),
                lost=int(lost.sum()),
                gained=int(gained.sum()),
                turnover_pct=float(100.0 * (lost.sum() + gained.sum()) / old.sum()),
                jaccard=float(inter / union) if union else np.nan,
                r3_pi1=storey_pi1(rf["pval_beta"]),
                cand_pi1=storey_pi1(cf["pval_beta"]),
                r3_median_pval_beta=float(rf["pval_beta"].median()),
                cand_median_pval_beta=float(cf["pval_beta"].median()),
                r3_median_true_df=float(rf["true_df"].median()),
                cand_median_true_df=float(cf["true_df"].median()),
                lost_orig_q_ge_002_frac=float(lost_near / lost.sum()) if lost.sum() else np.nan,
                lost_deep_orig_q_lt_001=lost_deep_q01,
                gained_orig_q_le_010_frac=float(gained_near / gained.sum()) if gained.sum() else np.nan,
                gained_deep_orig_q_gt_020=gained_deep_q20,
                max_abs_dlog10p_lost=float(dlogp[lost].max()) if lost.sum() else 0.0,
                max_abs_dlog10p_gained=float(dlogp[gained].max()) if gained.sum() else 0.0,
            ))

        # Chromosomal uniformity (feature level)
        chroms = c_f["variant_id"].str.split(":").str[0].str.removeprefix("chr").astype(int)
        old_sig = r_f["qval"] < 0.05
        new_sig = c_f["qval"] < 0.05
        for ch in range(1, 23):
            m = chroms == ch
            o = int((old_sig & m).sum())
            n = int((new_sig & m).sum())
            lo = int((old_sig & ~new_sig & m).sum())
            ga = int((~old_sig & new_sig & m).sum())
            chr_rows.append(dict(
                panel=panel,
                chrom=ch,
                tested=int(m.sum()),
                r3_q05=o,
                cand_q05=n,
                lost=lo,
                gained=ga,
                turnover_pct=float(100.0 * (lo + ga) / o) if o else np.nan,
            ))

        # Lead stability & exact in-sample LD for changed leads among originally significant features
        same_lead = old_sig & (r_f["variant_id"] == c_f["variant_id"])
        diff_lead = old_sig & (r_f["variant_id"] != c_f["variant_id"])

        s_old = r_f.loc[same_lead, "slope"].to_numpy()
        s_new = c_f.loc[same_lead, "slope"].to_numpy()
        rel_slope = np.abs(s_new - s_old) / np.abs(s_old)
        p_old = np.clip(r_f.loc[same_lead, "pval_nominal"].to_numpy(), 1e-300, 1.0)
        p_new = np.clip(c_f.loc[same_lead, "pval_nominal"].to_numpy(), 1e-300, 1.0)
        dlogp_same = np.abs(np.log10(p_new / p_old))

        changed_df = pd.DataFrame({
            "orig_variant_id": r_f.loc[diff_lead, "variant_id"],
            "cand_variant_id": c_f.loc[diff_lead, "variant_id"],
            "cand_q05": new_sig.loc[diff_lead],
        })
        r2_series = compute_changed_lead_ld(cand, rel, panel, gset, changed_df)
        r2_vals = r2_series.reindex(changed_df.index)
        r2_lt_08 = r2_vals < 0.8
        r2_lt_05 = r2_vals < 0.5
        r2_lt_02 = r2_vals < 0.2
        pos_old = changed_df["orig_variant_id"].str.split(":").str[1].astype(np.int64)
        pos_new = changed_df["cand_variant_id"].str.split(":").str[1].astype(np.int64)
        dist = (pos_new - pos_old).abs()

        lead_rows.append(dict(
            panel=panel,
            exposure="direct" if panel in EXPOSED_DIRECT else "indirect",
            orig_q05=int(old_sig.sum()),
            same_lead_n=int(same_lead.sum()),
            same_lead_slope_r=float(np.corrcoef(s_old, s_new)[0, 1]),
            same_lead_slope_rho=float(stats.spearmanr(s_old, s_new).statistic),
            same_lead_sign_flips=int(np.sum(s_old * s_new < 0)),
            same_lead_median_rel_slope_pct=float(100.0 * np.median(rel_slope)),
            same_lead_p95_rel_slope_pct=float(100.0 * np.percentile(rel_slope, 95)),
            same_lead_rel_slope_ge_10pct=int(np.sum(rel_slope >= 0.10)),
            same_lead_p_change_ge_10x=int(np.sum(dlogp_same >= 1.0)),
            same_lead_max_p_fold=float(10.0 ** dlogp_same.max()) if len(dlogp_same) else 1.0,
            changed_lead_n=int(diff_lead.sum()),
            changed_lead_pct=float(100.0 * diff_lead.sum() / old_sig.sum()),
            changed_lead_r2_valid=int(r2_vals.notna().sum()),
            changed_lead_median_r2=float(r2_vals.median()),
            changed_lead_r2_lt_08=int(r2_lt_08.sum()),
            changed_lead_r2_lt_08_pct_of_orig=float(100.0 * r2_lt_08.sum() / old_sig.sum()),
            changed_lead_r2_lt_08_still_sig=int((r2_lt_08 & changed_df["cand_q05"]).sum()),
            changed_lead_r2_lt_05=int(r2_lt_05.sum()),
            changed_lead_r2_lt_02=int(r2_lt_02.sum()),
            changed_lead_median_dist_bp=float(dist.median()) if len(dist) else np.nan,
        ))

        # Conditional signals & SuSiE comparison
        finemap_rows.append(compare_susie_and_cond(cand, rel, panel))

    print("3. Comparing results across panels...")
    cross_df = cross_panel_replication({"release_3.0": r3_features_cache, "candidate": cand_features_cache})

    pd.DataFrame(discovery_rows).to_csv(out_dir / "panel_discovery.tsv", sep="\t", index=False)
    pd.DataFrame(chr_rows).to_csv(out_dir / "chr_uniformity.tsv", sep="\t", index=False)
    pd.DataFrame(lead_rows).to_csv(out_dir / "lead_stability.tsv", sep="\t", index=False)
    pd.DataFrame(finemap_rows).to_csv(out_dir / "finemap_comparison.tsv", sep="\t", index=False)
    cross_df.to_csv(out_dir / "cross_panel_replication.tsv", sep="\t", index=False)
    print("Scientific review complete. Outputs written to", out_dir)


if __name__ == "__main__":
    main()
