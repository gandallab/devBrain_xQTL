"""Local checks of the transformation and threshold decisions. No cohort files required."""
import unittest
import numpy as np
from scipy.stats import norm,t
from build import normal
from verify_perm import nominal_threshold

class ControlTests(unittest.TestCase):
    def test_average_ties(self):
        x=np.array([[0.,0.,2.,3.],[3.,1.,4.,4.]])
        np.testing.assert_allclose(normal(x),norm.ppf([[.25,.25,.625,.875],[1.5/3.5,.5/3.5,3/3.5,3/3.5]]))

    def test_bad_input(self):
        for row in [[1.,1.,1.],[0.,1.,np.nan]]:
            with self.assertRaises(ValueError):
                normal(np.array([row]))

    def test_cutoff_at_shared_partial_correlation(self):
        eff=np.array([35.,85.25,124.,300.,524.])
        r=np.array([.01,.08,.22,.28,.41])
        def p(d):
            return 2*t.sf(np.sqrt(d*r*r/(1-r*r)),df=d)
        for df in (116,117,120,138,255,271,294,582):
            np.testing.assert_allclose(nominal_threshold(p(eff),eff,df),p(df),rtol=1e-7,atol=0)

    def test_invalid_cutoff(self):
        with np.errstate(invalid="ignore"):
            for raw in (0.,1.,np.nan):
                with self.assertRaises(ValueError):
                    nominal_threshold(np.array([raw]),np.array([70.]),130)

if __name__=="__main__":
    unittest.main()
