"""Check Release 3.1 source records and aggregate tables without lab data."""
import csv
import hashlib
from pathlib import Path

HERE = Path(__file__).resolve().parent
DOCS = HERE.parent / "docs/release_3.1"
TABLES = DOCS / "validation"


def read(path, *keys):
    with path.open(encoding="utf-8", newline="") as stream:
        rows = {}
        for row in csv.DictReader(stream, delimiter="\t"):
            key = tuple(row[name] for name in keys)
            if key in rows:
                raise ValueError(f"Duplicate {key} in {path.name}")
            rows[key] = row
        return rows


def require(ok, label):
    if not ok:
        raise ValueError(label)


def main():
    sources = read(HERE / "sources.tsv", "repository_file")
    exact = 0
    for (name,), entry in sources.items():
        path = (HERE / name).resolve()
        require(path.is_file() and (HERE in path.parents or DOCS in path.parents), name)
        if entry["source_type"] == "exact":
            require(hashlib.sha256(path.read_bytes()).hexdigest() == entry["installed_sha256"], name)
            exact += 1
        else:
            require(entry["source_type"] == "adapted", name)
    require((len(sources), exact) == (35, 25), "Source inventory")

    panels = read(DOCS / "panels.tsv", "panel")
    counts = read(TABLES / "panel_checks.tsv", "panel")
    installed = read(TABLES / "installed_checks.tsv", "panel")
    thresholds = read(TABLES / "threshold_audit.tsv", "panel", "mode")
    refits = read(TABLES / "pairing.tsv", "panel")
    summary = read(TABLES / "summary.tsv", "panel")
    sqtl = {k for k in panels if k[0].startswith("sqtl_")}
    require(len(panels) == 22 and panels.keys() == counts.keys() == installed.keys(), "Panels")
    require(len(sqtl) == 8 and sqtl == refits.keys() == summary.keys(), "Splicing panels")
    require(len(thresholds) == 36, "Threshold tables")
    for key, panel in panels.items():
        name, = key
        a, b = counts[key], installed[key]
        require(panel["N"] == b["N"] and b["genotype_chromosomes"] == b["tabix_leads"] == "22", name)
        require(float(b["max_relative_indexed_p_difference"]) <= 6e-5, name)
        require(panel["features_tested"] == a["features"] == b["features"], name)
        require(panel["coloc_ready_rows"] == a["rows"] == b["row_total_from_num_var"], name)
        require(panel["conditional_signals"] == a["conditional"] and panel["susie_cs"] == a["credible_sets"], name)
        feature = thresholds[name, "feature"]
        require(feature["tested"] == a["features"] and feature["q05"] == a["significant"] == panel["sig_features_q05"], name)
        if not name.startswith("eqtl_"):
            group = thresholds[name, "group"]
            require(int(group["q05"]) == float(a["grouped"]) == float(panel["sig_genes_q05_grouped"]), name)
        if key in sqtl:
            s = summary[key]
            require(a["source"] == "corrected" and a["cutoff_files_checked"] == "2", name)
            require(s["feature_corrected_q05"] == a["significant"] and s["output_rows"] == a["rows"], name)
            require(int(s["feature_original_q05"]) + int(s["feature_gained"]) - int(s["feature_lost"]) == int(a["significant"]), name)
            require(refits[key]["chr22_refits"] == "6547" and refits[key]["sign_mismatches"] == "0", name)
        else:
            require(a["source"] == "3.0" and a["cutoff_files_checked"] == "0", name)

    for key, row in thresholds.items():
        require(row["fitted_scale_discordant"] == row["converted_scale_discordant"] == "0", key)
        require(int(row["wrong_scale_discordant"]) == int(row["wrong_scale_extra"]) + int(row["wrong_scale_missed"]), key)
    require(sum(int(x["tested"]) for x in thresholds.values()) == 3_460_007, "Threshold decisions")
    require(sum(int(x["rows"]) for x in counts.values()) == 20_417_075_748, "Association rows")
    print(f"PASS: {exact} exact source digests, {len(panels)} panels, {len(thresholds)} threshold tables, {len(refits)} refit summaries")


if __name__ == "__main__":
    main()
