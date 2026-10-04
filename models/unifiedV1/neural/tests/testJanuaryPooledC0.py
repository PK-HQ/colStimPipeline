"""Scientific regressions for physical C0 pooling and shared-source uncertainty."""
import sys,tempfile,unittest
from pathlib import Path
import numpy as np
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import januaryPooledC0 as p

def groups():
    rng=np.random.RandomState(32)
    return {name:rng.normal(size=(24 if name=="R2C0" else 19 if name=="R4C0T0" else 20 if name=="R4C0T90" else 10,31))
            for run,cs,name in p.GROUPS}

class PooledC0Tests(unittest.TestCase):
    def test_pool_weights_trials_not_condition_means_or_equalized_targets(self):
        a=np.zeros((9,31));b=np.full((10,31),19.)
        pooled=p.pool_trials({3:a,13:b},(3,13))
        self.assertEqual(pooled.shape,(19,31));self.assertEqual(pooled[:,0].mean(),10)
        self.assertNotEqual(pooled[:,0].mean(),(a[:,0].mean()+b[:,0].mean())/2)
        with self.assertRaises(ValueError):p.pool_trials({3:a,13:np.empty((0,31))},(3,13))

    def test_same_target_low_effect_shared_both_visuals_without_target_merging(self):
        g={name:np.zeros((n,31)) for name,n in [("R2C0",24),("R2C40V0",12),("R2C40V90",12),
            ("R4C0T0",19),("R4C0T90",20),("R4C40V0T0",10),("R4C40V0T90",10),
            ("R4C40V90T0",10),("R4C40V90T90",10)]}
        g["R4C0T0"][:]=2;g["R4C0T90"][:]=5
        pt,d=p.run_analysis(g,p.resampling_plan(g,count=23))
        np.testing.assert_array_equal(pt["PooledC0Effect"][:,0,0],[2,5])
        np.testing.assert_array_equal(pt["ContrastModulation"][:,0,0],[-2,-5,-2,-5])
        np.testing.assert_array_equal(d["ContrastModulation"][:,0],d["ContrastModulation"][:,2])
        np.testing.assert_array_equal(d["ContrastModulation"][:,1],d["ContrastModulation"][:,3])

    def test_shared_baseline_covariance_not_independent_replica_noise(self):
        g=groups()
        for name in g:g[name][:]=0
        g["R2C0"][:]=np.arange(24)[:,None]
        pt,d=p.run_analysis(g,p.resampling_plan(g,count=70))
        np.testing.assert_array_equal(d["ContrastModulation"][:,0],d["ContrastModulation"][:,3])
        np.testing.assert_allclose(d["ContrastModulation"].mean(axis=1),d["ContrastModulation"][:,0],atol=1e-14)
        # Shared C0 baseline cancels exactly in target difference.
        np.testing.assert_array_equal(d["PooledC0Effect"][:,0]-d["PooledC0Effect"][:,1],np.zeros((70,3,5)))

    def test_true_pooled_bootstrap_can_change_nominal_group_composition(self):
        low=np.zeros((9,31));high=np.ones((10,31))
        pooled=p.pool_trials({3:low,13:high},(3,13));g={"pool":pooled}
        ix=p.resampling_plan(g,count=200)["pool"]
        draws=p.sample_means(pooled,ix)[:,0]
        self.assertGreater(draws.std(),0)
        self.assertTrue(np.any((ix>=9).sum(axis=0)!=10))
        self.assertTrue(np.any((ix>=9).sum(axis=0)!=9))
        # Averaging deterministic former condition means would have zero variance.
        self.assertNotEqual(draws.var(),0)

    def test_signed_alignment_changes_only_signed_projection(self):
        g=groups()
        for name in g:g[name][:]=0
        for v,t in p.PAIRS:g["R4C40V%dT%d"%(v,t)][:]=1 if t==0 else 3
        pt,d=p.run_analysis(g,p.resampling_plan(g,count=7))
        np.testing.assert_array_equal(pt["ContrastModulation"][:,0,0],[1,3,1,3])
        np.testing.assert_array_equal(pt["SignedContrastModulation"],[1,3,1,3])
        np.testing.assert_array_equal(pt["TargetAlignedSignedContrastModulation"],[-1,3,-1,3])

    def test_manual_pooled_map_and_column_arithmetic_equal_trial_means(self):
        rng=np.random.RandomState(48);maps=rng.normal(size=(3,4,19));mask=np.zeros((3,4),bool);mask[:,:2]=True
        a=maps[:,:,0:9][mask].mean(axis=0)[:,None];b=maps[:,:,9:19][mask].mean(axis=0)[:,None]
        pooled=p.pool_trials({3:a,13:b},(3,13))
        self.assertAlmostEqual(pooled.mean(),maps.mean(axis=2)[mask].mean(),places=14)
        # Different target apertures cannot be pooled as equal-amplitude measurements.
        second=np.zeros((3,4),bool);second[:,2:]=True
        self.assertNotEqual(maps.mean(axis=2)[mask].mean(),maps.mean(axis=2)[second].mean())

    def test_seed_plan_and_original_trial_indices_are_reproducible(self):
        g=groups();a=p.resampling_plan(g,count=11);b=p.resampling_plan(g,count=11)
        for key in a:np.testing.assert_array_equal(a[key],b[key])
        self.assertEqual(a["R4C0T0"].shape,(19,11));self.assertEqual(a["R4C0T90"].shape,(20,11))
        for key,ix in a.items():self.assertTrue(np.all((ix>=0)&(ix<len(g[key]))))
        c=p.resampling_plan(g,seed=p.SEED+1,count=11)
        self.assertFalse(np.array_equal(a["R2C0"],c["R2C0"]))

    def test_c0_congruency_undefined_and_summary_preserves_real40_labels(self):
        for i in (0,1):
            row=p.row_identity(i,True);self.assertEqual(row["Congruency"],"undefined")
            self.assertEqual(row["VisualOrientation"],"undefined")
        self.assertEqual(p.row_identity(0)["Congruency"],"congruent")
        self.assertEqual(p.row_identity(1)["Congruency"],"incongruent")

    def test_native_and_signed_joint_draws_survive_mat_export(self):
        g=groups();plan=p.resampling_plan(g,count=13);point,draws=p.run_analysis(g,plan)
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/"pooled.mat"
            p.write_native_mat(path,{"NativeDraws":draws["ContrastModulation"],
                "SignedDraws":draws["TargetAlignedSignedContrastModulation"],"PooledPositions":plan["R4C0T0"]+1})
            data=p.load_v5(path)
            np.testing.assert_array_equal(data["NativeDraws"],draws["ContrastModulation"])
            np.testing.assert_array_equal(data["SignedDraws"],draws["TargetAlignedSignedContrastModulation"])
            np.testing.assert_array_equal(data["PooledPositions"],plan["R4C0T0"]+1)

if __name__=="__main__":unittest.main()
