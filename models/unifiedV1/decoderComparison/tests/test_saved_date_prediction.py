"""Independent checks of predictive likelihood, scalar optimizer, and source leakage."""
import math,sys,unittest
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from auditSavedPhaseAndDatePrediction import probability,row_nll,fit_noise,fold_masks,partitions
class SavedPredictiveValidation(unittest.TestCase):
    def test_gaussian_link_and_actual_binomial(self):
        p=probability(np.array([0.,1.,-1.]),1.)
        np.testing.assert_allclose(p,[.5,.8413447460685429,.15865525393145707],rtol=1e-14)
        self.assertAlmostEqual(row_nll(np.array([0.]),np.array([3]),np.array([10]),1.).item(),10*math.log(2),places=13)
    def test_tail_clipping(self):
        np.testing.assert_array_equal(probability(np.array([-1e4,1e4]),1.),[1e-10,1-1e-10])
        self.assertTrue(np.all(np.isfinite(row_nll(np.array([-1e4,1e4]),np.array([1,1]),np.array([10,10]),1.))))
    def test_optimizer_known_binomial_optimum_three_bands(self):
        # 75/100 successes => Phi(DV/sigma)=.75. Known Gaussian quantile.
        expected=np.array([.2,1.,5.]); dv=expected*.6744897501960817
        sigma,value,hits=fit_noise(dv,np.array([75]*3),np.array([100]*3),np.array([1,2,3]),1.)
        np.testing.assert_allclose(sigma,expected,rtol=1e-7)
        self.assertAlmostEqual(value,-3*(75*math.log(.75)+25*math.log(.25)),places=10)
        self.assertFalse(any(hits))
    def test_endpoint_minimum_retained(self):
        sigma,_,hits=fit_noise(np.ones(3),np.ones(3)*100,np.ones(3)*100,np.array([1,2,3]),1.)
        np.testing.assert_allclose(sigma,.01,rtol=1e-14)
        self.assertTrue(all(hits))
    def test_missing_training_band_rejected(self):
        with self.assertRaises(AssertionError): fit_noise(np.ones(2),np.ones(2),np.ones(2),np.array([1,2]),1.)
    def test_date_test_and_shared_cross_date_alias_purged(self):
        o=pd.DataFrame(dict(ObservationID=['held','shared','train'],SourceDate=['D1','D2','D2']))
        m=pd.DataFrame(dict(Session=['D1R1','D1R1','D2R1','D2R1'],ObservationID=['held','shared','shared','train']))
        train,test,extra=fold_masks(o,m,['D1R1'],'D1')
        np.testing.assert_array_equal(train,[False,False,True]); np.testing.assert_array_equal(test,[True,False,False]); np.testing.assert_array_equal(extra,[False,True,False])
    def test_block_union_scored_once(self):
        o=pd.DataFrame(dict(ObservationID=['shared','a','b'],SourceDate=['D1']*3))
        m=pd.DataFrame(dict(Session=['A','A','B','B'],ObservationID=['shared','a','shared','b']))
        train,test,_=fold_masks(o,m,['A'])
        np.testing.assert_array_equal(train,[False,False,True]); self.assertEqual(test.sum(),2)
    def test_mass_algebra_c0(self):
        f=.7; mass=f+(1-f)/4; total=np.array([-4.,0.,3.])
        c=total*f/mass; s=total*((1-f)/4)/mass
        np.testing.assert_allclose(c+s,total,atol=1e-15)
        np.testing.assert_allclose(c+4*s,total/mass,atol=1e-15)
if __name__=='__main__': unittest.main(verbosity=2)