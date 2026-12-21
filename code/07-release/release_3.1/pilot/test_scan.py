"""Small deterministic checks for window boundaries, allele direction, and fixed-lead handling."""
import unittest
import numpy as np
import pandas as pd
from scipy.stats import t

# The tests exercise the fit independently of the cluster-only PLINK reader.
from scan import normalized, scan


class TestScan(unittest.TestCase):
    def test_scores(self):
        q = normalized(np.array([[2., 1., 2., 4.], [1., 2., 3., 3.]]))
        from scipy.special import ndtri
        np.testing.assert_allclose(q,ndtri([[.5, .125, .5, .875], [.5/3.5,1.5/3.5,3/3.5,3/3.5]]))

    def test_scan_against_direct_ols(self):
        rng = np.random.default_rng(2201)
        n = 80
        cov = rng.normal(size=(2,n))
        variants = rng.binomial(2, .32, size=(7,n)).astype(np.float32)
        variants[1] = variants[2]  # two identical leads in the window
        variants[5] = 0
        phenotypes = np.array([1.2*variants[2] + cov[0], -1.4*variants[4] + cov[1]])
        phenotypes += .2 * rng.normal(size=(2,n))
        sites = np.array([999999, 1000000, 1500000, 2000000, 3000000, 3000001, 3000002])
        at = np.array([2000000, 2000001])
        ids = pd.Index([f"v{i}" for i in range(7)])
        leads = np.array([2,5])
        tested, best, err = scan(variants, phenotypes, cov, sites, at, leads, ids)
        self.assertEqual(tested.tests.tolist(),[4,3])
        self.assertEqual(best.tolist(),[2,4])
        self.assertLess(err,1e-10)
        self.assertTrue(np.isnan(tested.ref_beta.iloc[1]))
        for i, v in enumerate(best):
            design = np.column_stack([np.ones(n),cov.T,variants[v]])
            y = phenotypes[i]
            b = np.linalg.lstsq(design,y,rcond=None)[0]
            df = n - design.shape[1]
            se = np.sqrt(np.sum((y-design@b)**2)/df*np.linalg.inv(design.T@design)[-1,-1])
            self.assertAlmostEqual(tested.beta.iloc[i], b[-1])
            self.assertAlmostEqual(np.log10(tested.min_p.iloc[i]),np.log10(2*t.sf(abs(b[-1]/se),df)))
        self.assertTrue(tested.beta.iloc[0]>0 and tested.beta.iloc[1]<0)


if __name__ == "__main__":
    unittest.main()
