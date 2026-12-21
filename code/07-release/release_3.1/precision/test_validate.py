"""Negative controls for the two-exception route. No study files needed."""
from copy import deepcopy
import json
from pathlib import Path
import sys
import unittest
from unittest.mock import Mock, patch

import numpy as np
import pandas as pd
from test_diagnose import d

with patch.dict(sys.modules, {"diagnose": d}):
    import validate as v


class Selection(unittest.TestCase):
    def setUp(self):
        self.f = pd.DataFrame({
            "variant_id": ["chr1:10:A:G", "chr2:20:C:A", "chr3:30:T:C", "chr4:40:A:T"],
            "pval_nominal": [1e-100, 2e-100, .2, .3], "slope": [.4, -.5, .1, .1],
            "slope_se": .1, "num_var": 10, "start_distance": 1, "af": .2
        }, index=list("abcd"))
        self.cp = self.f.copy()
        self.errors = pd.Series([6.1e-5, 6.3e-5, v.TOL, 0.0], index=self.f.index)
        self.minima = pd.DataFrame({
            "min_p": self.f.pval_nominal[:2]*(1+self.errors[:2]),
            "variant_id_of_min_p": self.f.variant_id[:2], "chrom": [1, 2],
            "pos_hg38_of_min_p": [10, 20]
        })
        self.old = [dict(p_feature=self.f.loc[i, "pval_nominal"], p_export=self.minima.loc[i, "min_p"],
                         tested=10, export_feature_error=self.errors[i]) for i in "ab"]
        self.prior = dict(tested_features=4, passed_original=2, max_other_error=v.TOL,
                          comparisons=[dict(export_feature_error=self.errors[i]) for i in "ab"])

    def run_check(self):
        return v.identify(self.f, self.minima, self.errors, self.cp, self.prior, self.old)

    def test_exactly_original_two_and_inclusive_boundary(self):
        self.assertEqual(list(self.run_check()), ["a", "b"])

    def test_extra_failure_or_nonfinite(self):
        for bad in (np.nextafter(v.TOL, 1.), np.inf, np.nan, -np.inf):
            with self.subTest(bad=bad), self.assertRaises(RuntimeError):
                self.errors["c"] = bad
                self.run_check()

    def test_substitution_with_same_count_and_values(self):
        self.minima.index = ["a", "d"]
        self.errors["b"], self.errors["d"] = 0., self.errors["b"]
        with self.assertRaisesRegex(RuntimeError, "identity"):
            self.run_check()

    def test_alternate_lead_or_location(self):
        for col, new in [("variant_id_of_min_p", "chr1:10:G:A"), ("chrom", 8),
                         ("pos_hg38_of_min_p", 11), ("min_p", 1e-99)]:
            saved = self.minima.copy()
            with self.subTest(col=col), self.assertRaises(RuntimeError):
                self.minima.loc["a", col] = new
                self.run_check()
            self.minima = saved

    def test_checkpoint_tamper_and_ambiguous_anchor(self):
        self.cp.loc["a", "slope"] *= -1
        with self.assertRaisesRegex(RuntimeError, "checkpoint"):
            self.run_check()
        self.cp = self.f.copy()
        for frame in [self.cp, self.f]:
            frame.loc["d", "pval_nominal"] = frame.loc["a", "pval_nominal"]
        with self.assertRaisesRegex(RuntimeError, "identity"):
            self.run_check()

    def test_reference_drift(self):
        self.old[1]["export_feature_error"] = self.errors["a"]
        with self.assertRaisesRegex(RuntimeError, "prior"):
            self.run_check()

    def test_table_controls_and_unchanged_maximum(self):
        log = pd.DataFrame({0: dict(panel=v.PANEL, genotype_set="mixed", N=d.N, features=4,
                                    rows_in=40, rows_out=40, rows_no_variant_annotation=0,
                                    bytes=222, rows_se_not_finite=1, rows_feature_unannotated=2)})
        meta = pd.DataFrame([dict(N=d.N, coloc_ready_rows=40)], index=[v.PANEL])
        chroms = "\n".join(map(str, range(1, 23)))
        with (patch.object(d, "table", side_effect=lambda path, **kw: log if path.name == "build_log.tsv" else meta),
              patch.object(Path, "read_text", return_value=json.dumps({"nominal_pairs": 40})),
              patch.object(Path, "stat", return_value=Mock(st_size=222)),
              patch.object(v.subprocess, "check_output", return_value=chroms) as index,
              patch.object(d, "check_chromosome_probes", return_value=22) as probes):
            def check():
                return v.check_base(Path("run"), Path("release"), self.f, self.errors)
            stats = check()
            self.assertEqual(stats["max_relative_min_p_error"], self.errors.max())
            self.assertEqual(stats["unusable"], 1)
            probes.return_value = 21
            with self.assertRaisesRegex(RuntimeError, "ordinary chromosome"):
                check()
            probes.return_value = 22
            index.return_value = chroms.replace("22", "21")
            with self.assertRaisesRegex(RuntimeError, "chromosome index"):
                check()
            index.return_value = chroms
            log.loc["rows_out", 0] = 39
            with self.assertRaisesRegex(RuntimeError, "conversion totals"):
                check()


class Evidence(unittest.TestCase):
    def setUp(self):
        self.fit = dict(p_nominal=1e-150, p_feature=1.000063e-150, p_export=1e-150, tested=10,
                        nominal_replay=0., feature_replay=0., corr_float32_steps=.7,
                        ties=1, lead_gap=0., slope_signs_agree=True, stored_slopes_equal=True,
                        cutoff_agreement=True, significant=True, qr_p_err=1e-12, qr_beta_err=1e-15,
                        p=1e-150, beta=.67, se=.002, af_error=2e-8, slope_error=1e-7, se_error=9e-9)

    def test_reject_falsified_precision_or_fit_evidence(self):
        v.certify(deepcopy(self.fit), self.fit)
        for field, bad in dict(p_nominal=1.00001e-150, p_feature=1e-150, p_export=1.1e-150,
                               p=2e-150, nominal_replay=1e-15, feature_replay=1e-16,
                               ties=2, lead_gap=1e-13, corr_float32_steps=1.01, qr_p_err=1e-5,
                               qr_beta_err=np.nan, beta=-.67, se=.009, af_error=.01, se_error=np.inf,
                               slope_error=2e-5, stored_slopes_equal=False, slope_signs_agree=False,
                               cutoff_agreement=False, significant=False, tested=11).items():
            with self.subTest(field=field), self.assertRaises(RuntimeError):
                v.certify({**self.fit, field:bad}, self.fit)

    def test_indexed_export(self):
        row = [""]*21
        z = v.norm.isf(self.fit["p_nominal"]/2)
        row[9:14] = [".67", "%.6g" % (.67/z), "%.5g" % z, "1e-150", ".3"]
        row[20] = "TRUE"
        hit = pd.Series(dict(slope=.67, af=.7))
        v.indexed_values(row, hit, self.fit)
        for col, bad in [(9,"-.67"), (10,".002"), (11,"0"), (12,"1.0001e-150"), (13,".7"), (20,"FALSE")]:
            modified = row.copy()
            modified[col] = bad
            with self.subTest(col=col), self.assertRaises(RuntimeError):
                v.indexed_values(modified, hit, self.fit)


if __name__ == "__main__":
    unittest.main()
