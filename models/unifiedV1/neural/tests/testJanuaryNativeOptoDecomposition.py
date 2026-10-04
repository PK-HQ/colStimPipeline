"""Scientific regression tests for new empirical native means and pairing."""
import copy, sys, tempfile, unittest
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import januaryNativeOptoDecomposition as n

def masks():
    snr=np.ones((4,4),bool); outer=snr.copy()
    a=snr.copy(); a[3]=False
    b=snr.copy(); b[0]=False
    columns=np.zeros((4,4,2),bool); columns[:,:2,0]=True; columns[:,2:,1]=True
    return snr,outer,a,b,columns

def fixture():
    base={f:np.ones((2 if f=="StimPosCond" else 1,11)) for f in n.VISUAL_FIELDS}
    opto={f:np.ones((2 if f=="StimPosCond" else 1,22)) for f in n.VISUAL_FIELDS}
    opto["ProjImg"]=[""]*22; opto["ProjImgGain"]=np.ones((1,22)); rows=[]
    for j,(oc,bc,v,c,t) in enumerate(n.LINKS,1):
        for source,cond in [(base,bc),(opto,oc)]:
            source["GaborOrt"][0,cond-1]=v; source["StimCon"][0,cond-1]=c
        opto["ProjImg"][oc-1]="PK/ColSeries/20240126/"+("O00000HE0016G075S00100C74.bmp" if t==0 else "O09000HE0016G080S00100C64.bmp")
        rows.append(dict(PointID=j,R4Condition=oc,R2Condition=bc,VisualOrientation=v,Contrast=c,Target="T%d"%t))
    return base,opto,rows

class NativeTests(unittest.TestCase):
    def test_exact_linkage_and_acquisition_identity(self):
        b,o,r=fixture(); n.check_links(b,o,r)
        wrong=copy.deepcopy(r); wrong[0]["R2Condition"]=1
        with self.assertRaises(ValueError):n.check_links(b,o,wrong)
        o["DurationTOn"][0,2]+=1
        with self.assertRaises(ValueError):n.check_links(b,o,r)

    def test_canonical_masks_reused_and_target_apertures_not_merged(self):
        args=masks(); roi,support=n.build_masks(*args)
        np.testing.assert_array_equal(roi[0,0],args[0])
        np.testing.assert_array_equal(roi[1,0],args[2]); np.testing.assert_array_equal(roi[1,1],args[3])
        np.testing.assert_array_equal(support[0,1,3],support[0,1,2])
        self.assertTrue(np.all(support.sum(axis=(-2,-1))>0))
        outside=list(masks()); outside[1][0,0]=False
        with self.assertRaises(ValueError):n.build_masks(*outside)
        empty=list(masks()); empty[-1][:,:,1]=False
        with self.assertRaises(ValueError):n.build_masks(*empty)

    def test_native_manual_roi_mean_no_filter_sum_or_sign_flip(self):
        _,support=n.build_masks(*masks())
        data=np.arange(4*4*4,dtype=float).reshape((4,4,4),order="F")/100
        result=n.means_from_native(data,{2:np.array([4,1])},support)[2]
        self.assertAlmostEqual(result[:,0,0,0].mean(),data[:,:,[3,0]].mean())
        self.assertAlmostEqual(result[0,1,0,1],np.mean([.48,.49,.50,.52,.53,.54])) # independent explicit 3-row aperture
        self.assertAlmostEqual(result[0,0,1,3],data[:,2:,3].mean())
        bad=data.copy(); bad[0,0,3]=np.nan
        with self.assertRaises(ValueError):n.means_from_native(bad,{2:np.array([4])},support)

    def test_saved_valid_lists_order_and_negative_outcome(self):
        ts={"Header":{"Index":{"iBLKTrial":np.array([1,3,4]),"iValidBLKCond":[np.array([2,1])],
                             "iValidBLKTrialCond":[np.array([3,1])]}},
            "Trial":{"Items":[dict(CurrCond=np.array([1]),Outcome=np.array([-1]),FlagOIBLK=np.array([1])) for _ in range(4)]}}
        slices,trials=n.trial_lists(ts,3)
        np.testing.assert_array_equal(slices[1],[2,1]); np.testing.assert_array_equal(trials[1],[3,1])
        ts["Header"]["Index"]["iValidBLKTrialCond"][0]=np.array([1,3])
        with self.assertRaises(ValueError):n.trial_lists(ts,3)

    def test_bootstrap_pairing_shared_baseline_and_covariance(self):
        rng=np.random.RandomState(20); b={c:rng.normal(size=(3,3,2,5)) for c in (2,6,7,11)}
        # Null opto: subtracting identical shared baseline must cancel exactly across targets.
        o={x[0]:np.zeros((3,3,2,5)) for x in n.LINKS}
        for c in b:b[c][:,:,1,:]=b[c][:,:,0,:]
        plan={c:np.array([[0,1,2,1],[1,2,0,0],[2,0,1,2]]) for c in b}
        op={c:next(iter(plan.values())).copy() for c in o}
        pt,d,mod,md,vis,vd=n.effects_from_trials(b,o,plan,op)
        np.testing.assert_array_equal(d[:,0],d[:,1]); np.testing.assert_array_equal(md[:,0],md[:,1])
        np.testing.assert_allclose(md[:,0],d[:,2]-d[:,0],rtol=0,atol=0)
        self.assertEqual(np.cov(d[:,0,0,0],d[:,1,0,0])[0,1],np.var(d[:,0,0,0],ddof=1))
        # Mean of correlated replicas, not a combination of marginal intervals.
        np.testing.assert_allclose(md.mean(axis=1),np.stack([md[:,i] for i in range(4)]).mean(axis=0))

    def test_plan_reproduction_guard_and_descriptive_statistics(self):
        base={c:np.array([1.,2.,4.]) for c in (2,6,7,11)}
        opto={x[0]:np.array([2.,5.]) for x in n.LINKS}
        rng=np.random.RandomState(4172603); baseline={}
        for c in sorted(base):
            ix=np.floor(rng.random_sample(3*40)*3).astype(int).reshape((3,40),order="F")
            baseline[c]=base[c][ix].mean(axis=0)
        original=[]
        for oc,bc,*_ in n.LINKS:
            ix=np.floor(rng.random_sample(2*40)*2).astype(int).reshape((2,40),order="F")
            original.append(opto[oc][ix].mean(axis=0)-baseline[bc])
        p2,p4,error=n.reconstruct_plan(base,opto,4172603,40,np.array(original).T)
        self.assertEqual(error,0)
        with self.assertRaises(ValueError):n.reconstruct_plan(base,opto,4172604,40,np.array(original).T)
        s=n.statistics(np.array([0.]),np.array([[-2.],[0.],[2.]]))
        self.assertEqual(s["SE"][0],2); self.assertEqual(s["FractionAboveZero"][0],1/3)
        self.assertEqual(s["FractionBelowZero"][0],1/3)
        np.testing.assert_allclose([s["CI95Low"][0],s["CI95High"][0]],[-1.9,1.9])

    def test_target_opponent_common_mode_covariance_cancels(self):
        point=np.zeros((4,3,5)); draws=np.zeros((3,4,3,5))
        common=np.array([-2.,0.,2.])[:,None,None]
        draws[:,:,:,3]=common+2; draws[:,:,:,4]=common
        point[:,:,3]=2
        with tempfile.TemporaryDirectory() as temp:
            stats=n.redistribution_summary(temp,point,draws)
        np.testing.assert_array_equal(stats["Estimate"],2*np.ones((4,3)))
        np.testing.assert_array_equal(stats["SE"],np.zeros((4,3)))
        np.testing.assert_array_equal(stats["CI95Low"],stats["Estimate"])
    def test_matlab_dimension_and_saved_indices_roundtrip(self):
        with tempfile.TemporaryDirectory() as temp:
            path=Path(temp)/"native.mat"
            a=np.arange(2*3*4).reshape((2,3,4),order="F")
            n.write_native_mat(path,{"NativeDeltaMaps":a,"ResamplingPositions":np.array([[1,2],[2,1]])})
            result=n.load_v5(path)
            np.testing.assert_array_equal(result["NativeDeltaMaps"],a)
            np.testing.assert_array_equal(result["ResamplingPositions"],[[1,2],[2,1]])

if __name__=="__main__":unittest.main()
