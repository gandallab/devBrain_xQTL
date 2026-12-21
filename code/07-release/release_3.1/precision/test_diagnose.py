"""Deterministic in-memory tests. No cohort access or Slurm job required."""
import sys
import unittest
from unittest.mock import patch
import numpy as np
from scipy import stats

# These tests exercise arithmetic only. A local workstation need not have a PLINK reader.
with patch.dict(sys.modules, {"pgenlib": object()}):
    import diagnose as d


class ArithmeticTests(unittest.TestCase):
    def fixture(self, corr):
        rng = np.random.default_rng(20261218)
        c = np.column_stack((np.ones(d.N), rng.normal(size=(d.N, d.NCOV))))
        q, _ = np.linalg.qr(np.column_stack((c, rng.normal(size=(d.N, 3)))))
        u, v, w = q[:, -3:].T
        # ALT doses have a covariate component. The conditional slope is known analytically.
        g = np.stack([1 + 2*u + .3*q[:, 1], 1 + w])
        y = 2 + q[:, 2] + 3 * (corr*u + np.sqrt(1 - corr**2)*v)
        return c, g, y

    def test_known_ols_both_directions_and_extreme_tails(self):
        for rho in (-.85730433, .87, -.5, .08):
            c, g, y = self.fixture(rho)
            out = d.fit64(c, g, y, 0)
            self.assertAlmostEqual(out["beta"], 1.5*rho, places=12)
            self.assertAlmostEqual(out["se"], 1.5*np.sqrt((1-rho**2)/d.DF), places=12)
            # Squared t has an F(1,df) distribution. Compare relatively, including at P < 1e-150.
            ref = stats.f.sf(d.DF*rho**2/(1-rho**2), 1, d.DF)
            self.assertLess(abs(out["p"]/ref - 1), 1e-10)
            self.assertEqual(out["lead_gap"], 0)
            self.assertEqual(out["ties"], 1)

    def test_lead_ranking_and_ties(self):
        c, g, y = self.fixture(.86)
        alt = g[1] + .1*(g[0]-1)
        weaker = d.fit64(c, np.stack((alt, g[0])), y, 0)
        self.assertGreater(weaker["lead_gap"], .5)
        equal = d.fit64(c, np.stack((g[0], 2-g[0])), y, 0)
        self.assertEqual(equal["ties"], 2)

    def test_rejects_singular_and_lower_precision_designs(self):
        c, g, y = self.fixture(.83)
        with self.assertRaisesRegex(RuntimeError, "precision"):
            d.fit64(c, g.astype(np.float32), y, 0)
        c[:, 2] = c[:, 1]
        with self.assertRaisesRegex(RuntimeError, "rank"):
            d.fit64(c, g, y, 0)

    def test_fixed_numeric_example_and_corrupted_target(self):
        # Same float32 correlation. The two t-statistic paths lie across the production limit.
        p_raw, p_feature = 5.813002497438874e-170, 5.812630141696024e-170
        self.assertGreater(abs(p_raw/p_feature-1), d.TOL)
        good = d.precision_replay(p_raw, p_feature, -.85730433)
        self.assertLess(good["feature_replay"], 1e-10)
        self.assertLess(good["nominal_replay"], 1e-10)
        self.assertLess(good["corr_float32_steps"], 1)
        corrupted = d.precision_replay(p_raw, p_feature*1.00001, -.85730433)
        self.assertGreater(corrupted["feature_replay"], 9e-6)
        wrong = d.precision_replay(p_raw*1.00001, p_feature, -.85730433)
        self.assertGreater(wrong["nominal_replay"], 9e-6)


if __name__ == "__main__":
    unittest.main()
