"""Read-only reproduction of the Dec 17 splice-label finding on Respublica.

Reads headers, the first 24 introns, and small metadata files in place.
Only aggregate results leave the process. This is a forensic check of the
original build, not a certification test for a future corrected release.
"""

import csv
import gzip
import os
import math
import re
import sys
from collections import Counter
from itertools import islice
from pathlib import Path
from statistics import NormalDist

SOURCE = Path(os.environ["W"])
RELEASE = Path(os.environ["R"])
BUILD = Path(os.environ["S"])
ROWS = 24
PANELS = {"mixed", "eur", "amr", "afr", "tri1", "tri2", "female", "male"}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def table(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def first_rows(path, skip):
    """A BED has four feature fields. The intermediate matrices have row names."""
    with (gzip.open(path, "rt") if path.suffix == ".gz" else path.open()) as handle:
        names = [s.split(".STAR")[0] for s in handle.readline().split()[skip if skip == 4 else 0:]]
        data = {}
        for line in islice(handle, ROWS):
            row = line.split()
            require(len(row) == len(names) + skip, "unexpected feature width")
            data[row[skip - 1]] = row[skip:]
    require(len(data) == ROWS and len(names) == len(set(names)), "incomplete or duplicate keys")
    return names, data


def source_pair():
    """Anchor the name suffix to the alignment path and original extraction task."""
    code = SOURCE / "sqtl_new/code"
    script = (code / "step-05-bam2junc.sh").read_text()
    require("BAM_LIST=allBAMfiltered.txt" in script, "unknown alignment list")
    task = int(re.search(r"SGE_TASK_ID\} == (\d+)", script)[1])
    renamed = re.search(r"BAM_FILE_NAME=([^\s]+?)\.STAR", script)[1]
    geno = table(RELEASE / "00_restricted/geno_to_qtl_654.tsv")
    study = {r["qtl_sample"]: r["study"].replace("libd_1M", "libd") for r in geno}
    metadata = table(SOURCE / "eqtl_new/metadata_654.tsv")
    require(study == {r["Subject"]: r["study"] for r in metadata}, "study maps differ")
    keys = []
    for i, line in enumerate((code / "allBAMfiltered.txt").read_text().splitlines(), 1):
        p = Path(line)
        key = renamed if i == task else p.parts[-2]
        if i == task:
            require(renamed == p.parts[-2] + ".1", "extraction suffix changed")
        require(study[key] == p.parts[-3].lower().removesuffix("_sqtl_new"), "wrong study key")
        keys.append(key)
    require(len(keys) == len(study) == len(geno) == 654 and set(keys) == set(study), "key mismatch")
    cluster = SOURCE / "sqtl_new/cluster"
    order = [Path(s).name.split(".STAR")[0] for s in (cluster / "leafcutter_sortedlibs").read_text().splitlines()]
    base = "leafcutter_perind.counts.nochr.gz.qqnorm_all"
    before, raw = first_rows(cluster / (base + ".gz"), 4)
    after, fixed = first_rows(cluster / (base + "_fixSubj.tsv"), 1)
    adjusted, values = first_rows(cluster / (base + "_fixSubj_combat.tsv"), 1)
    require(order == before and set(order) == set(after) == set(keys), "source alignment changed")
    idx = [i for i, (a, b) in enumerate(zip(before, after)) if a != b]
    pair = {renamed, renamed.removesuffix(".1")}
    require(len(idx) == 2 and {order[i] for i in idx} == pair, "expected reversal absent or different")
    require({study[k] for k in pair} == {"hdbr", "walker"}, "unexpected study pair")
    require(raw == fixed and all(r[idx[0]] != r[idx[1]] for r in raw.values()), "values changed or tied")
    require(adjusted == after, "study adjustment label order changed")
    return pair, after, values


def normal_scores(row):
    """Replicate tq_common.fastqtl_normal, including its denominator for tied ranks."""
    ranks = {}
    seen = 0
    for value, count in sorted(Counter(row).items()):
        ranks[value] = seen + (count + 1) / 2
        seen += count
    divisor = max(ranks.values())
    normal = NormalDist()
    return [normal.inv_cdf((ranks[x] - 0.5) / divisor) for x in row]


def check_panel(recipe, pair, labels, adjusted):
    name = "sqtl_" + recipe["panel"]
    installed = RELEASE / "00_restricted/panel_inputs" / name
    inputs = BUILD / "inputs" / name
    for f in ("samples.txt", "covariates.tsv"):
        require((installed / f).read_bytes() == (inputs / f).read_bytes(), "staged inputs changed")
    samples = (installed / "samples.txt").read_text().split()
    source, old = first_rows(Path(recipe["phenotype_bed"]), 4)
    current, staged = first_rows(inputs / "pheno.bed.gz", 4)
    require(current == samples and old.keys() == staged.keys() == adjusted.keys(), "unaligned input")
    if recipe["panel"] == "mixed":
        require(source == labels, "mixed phenotype labels changed")
    keep = [source.index(s) for s in samples]
    direct = pair.intersection(samples)
    for feature, row in old.items():
        expected = normal_scores([float(row[i]) for i in keep])
        actual = list(map(float, staged[feature]))
        require(all(math.isclose(x, y, rel_tol=5.1e-6, abs_tol=1e-9)
                    for x, y in zip(expected, actual)), "rank transform mismatch")
        for key in direct:
            other, = pair - {key}
            obs = float(row[source.index(key)])
            ref = adjusted[feature]
            same = math.isclose(obs, float(ref[labels.index(key)]), rel_tol=1e-6, abs_tol=1e-8)
            alt = math.isclose(obs, float(ref[labels.index(other)]), rel_tol=1e-6, abs_tol=1e-8)
            require(same and not alt, "ambiguous or changed assignment")
    return len(direct)


def main():
    pair, labels, adjusted = source_pair()
    recipe = table(BUILD / "src2020/fillin_recipe.tsv")
    rows = [r for r in recipe if r["qtl"] == "sqtl"]
    require(len(rows) == len(PANELS) and {r["panel"] for r in rows} == PANELS, "unexpected panels")
    counts = {r["panel"]: check_panel(r, pair, labels, adjusted) for r in rows}
    require(counts["mixed"] == 2, "mixed panel composition changed")
    print(f"Reproduced the two-label reversal. Checked {ROWS} introns per panel.")
    print("Panels retaining at least one of the two labels:", ", ".join(k for k, n in counts.items() if n))
    print("Neither label retained:", ", ".join(k for k, n in counts.items() if not n))
    print("This checks input provenance only. Effect sizes and significance were not reassessed.")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        # Exception text or a traceback can include restricted identifiers.
        print(f"Inconclusive ({type(exc).__name__}). Check the build and source files on the cluster.",
              file=sys.stderr)
        sys.exit(2)
