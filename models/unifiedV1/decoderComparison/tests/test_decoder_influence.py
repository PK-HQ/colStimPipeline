"""Tests for shared-source influence accounting, not decoder model definitions."""
import sys
import unittest
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from analyzeCommonDecoderInterpretation import apportioned_rows,deletion_delta,bootstrap

class InfluenceAccounting(unittest.TestCase):
    def setUp(self):
        self.o=pd.DataFrame(dict(ObservationID=['shared','a','b'],DeltaFSPvsColumnar=[6.,2.,-1.],
            DeltaFSPvsFeatureSF=[12.,4.,-2.],TrialCount=[10,10,10]))
        self.m=pd.DataFrame(dict(Session=['A','A','B','B'],ObservationID=['shared','a','shared','b']))
    def test_shared_baseline_not_counted_twice(self):
        x=apportioned_rows(self.o,self.m)
        self.assertEqual(x.AllocatedDeltaFSPvsColumnar.sum(),7)
        self.assertEqual(x.AllocatedTrialCount.sum(),30)
        self.assertEqual(x.groupby('Session').AllocatedDeltaFSPvsColumnar.sum().to_dict(),{'A':5.,'B':2.})
    def test_duplicate_membership_does_not_change_score(self):
        x=apportioned_rows(self.o,pd.concat([self.m,self.m.iloc[[0]]]))
        self.assertEqual(x.AllocatedDeltaFSPvsColumnar.sum(),7)
    def test_source_union_deletion_counts_shared_source_once(self):
        self.assertEqual(deletion_delta(self.o,self.m,['A']),-1)
        self.assertEqual(deletion_delta(self.o,self.m,['A','B']),0)
        self.assertEqual(deletion_delta(self.o,self.m,[]),7)
    def test_missing_observation_membership_rejected(self):
        with self.assertRaises(AssertionError):apportioned_rows(self.o,self.m[self.m.ObservationID!='b'])
    def test_stratified_resampling_preserves_fixed_constant_per_stratum(self):
        scores=bootstrap(np.array([2.,2.,-1.,-1.]),np.array([1,1,2,2]),1000,42)
        np.testing.assert_array_equal(scores,np.full(1000,2.))
    def test_deterministic_pairing_can_reveal_reversal(self):
        a=bootstrap(np.array([6.,-5.]),np.array([1,1]),1000,42)
        np.testing.assert_array_equal(a,bootstrap(np.array([6.,-5.]),np.array([1,1]),1000,42))
        self.assertTrue((a<0).any());self.assertTrue((a>0).any())

if __name__=='__main__':unittest.main(verbosity=2)
