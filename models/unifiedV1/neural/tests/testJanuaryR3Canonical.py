"""R3 provenance, pooling/covariance, fixed-power aggregation regressions."""
import sys,unittest,csv,json
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from januaryNativeOptoDecomposition import load_v5,trial_lists,integer_vector
from januaryNeuralBehavioralBridge import ROOT,POOLED,PAIRS,condition_records,pool_behavior
from auditJanuaryR3Canonical import OUT,check_window,verify_c0
from summarizeLChamberBehaviorTargets import matlab_round_positive,aggregate_native,established_weighted_mean

def rows(path):
    with path.open(newline='',encoding='utf-8') as f:return list(csv.DictReader(f))
class CanonicalTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.report=json.loads((OUT/'r3CanonicalProvenance.json').read_text());cls.p=load_v5(OUT/'r3PooledC0.mat');cls.p4=load_v5(POOLED/'januaryPooledC0.mat')
        cls.ts=load_v5(cls.report['SourcePaths']['R3TS'],{'TS'})['TS'];cls.slices,cls.original=trial_lists(cls.ts,220)
        cls.neural=rows(OUT/'januaryNeuralBehavioralBridge.csv');cls.inter=rows(OUT/'januaryBridgeInteraction.csv');cls.beh=rows(OUT/'januaryBridgeBehavior.csv')
        cls.broot=ROOT/'l-chamber-behavior-targets';cls.bp=json.loads((cls.broot/'lBehaviorTargetProvenance.json').read_text())
    def test_native_trial_identity_and_invalid_slices_preserved(self):
        self.assertEqual(self.report['DataTrialShape'],[512,512,220]);self.assertEqual(sum(len(self.slices[c]) for c in range(3,23)),198)
        bad=dict(self.ts);bad['Header']=dict(self.ts['Header']);bad['Header']['Index']=dict(self.ts['Header']['Index']);bad['Header']['Index']['iValidBLKTrialCond']=list(self.ts['Header']['Index']['iValidBLKTrialCond']);bad['Header']['Index']['iValidBLKTrialCond'][2]=np.array([[9999]])
        with self.assertRaises(ValueError):trial_lists(bad,220)
    def test_exact_response_window_rejects_truncation(self):
        raw={'DataTrial':np.zeros((512,512,1)),'iFramesIntg':np.arange(4,11),'iFramesNmlTrial':np.arange(1,4),'iFramesAnch':np.arange(1,4)};check_window(raw)
        raw['iFramesIntg']=np.arange(4,10)
        with self.assertRaises(ValueError):check_window(raw)
    def test_c0_metadata_and_physical_group_counts(self):
        rec=condition_records(self.ts,3);verify_c0(self.ts['Header']['Conditions'],rec);b=pool_behavior(rec)
        self.assertEqual(b[3,None,0,0]['N'],20);self.assertEqual(b[3,None,0,90]['N'],20)
        self.assertEqual(b[3,None,0,0]['Choice90'],6);self.assertEqual(b[3,None,0,90]['Choice90'],14)
        self.assertEqual(len(self.p['R3C0T0TrialObservables']),20);self.assertEqual(len(self.p['R3C0T90TrialObservables']),20)
    def test_physical_difference_blocks_pooling(self):
        c=dict(self.ts['Header']['Conditions']);c['GaborSF']=np.asarray(c['GaborSF']).copy();c['GaborSF'][0,12]+=1
        with self.assertRaises(ValueError):verify_c0(c,condition_records(self.ts,3))
    def test_shared_baseline_bootstrap_positions_are_exact(self):
        for k in ('R2C0','R2C40V0','R2C40V90'):
            np.testing.assert_array_equal(self.p[k+'ResamplingPositions'],self.p4[k+'ResamplingPositions']);np.testing.assert_allclose(self.p[k+'TrialObservables'],self.p4[k+'TrialObservables'],atol=1e-12,rtol=0)
    def test_independent_opto_rng_not_artificial_cross_run_pairing(self):
        self.assertFalse(np.array_equal(self.p['R3C0T90ResamplingPositions'],self.p4['R4C0T90ResamplingPositions']))
        self.assertEqual(int(self.p['Seed'].item()),4172604)
    def test_pool_weights_are_underlying_trials(self):
        for t in (0,90):
            a=self.p[f'R3C0T{t}TrialObservables'];ids=self.p[f'R3C0T{t}TrialIdentity'];self.assertEqual(len(set(ids[:,1])),len(a))
            np.testing.assert_allclose(self.p['PooledC0Effect'][t//90],a.mean(axis=0)[:30].reshape(3,2,5)[:,t//90,:]-self.p['R2C0TrialObservables'].mean(axis=0)[:30].reshape(3,2,5)[:,t//90,:],atol=1e-14)
    def test_one_c0_effect_reused_by_both_visual_comparisons(self):
        expected=self.p['C40Effect']-self.p['PooledC0Effect'][[0,1,0,1]]
        np.testing.assert_allclose(expected,self.p['ContrastModulation'],atol=1e-14)
        expected=self.p['C40EffectDraws']-self.p['PooledC0EffectDraws'][:,[0,1,0,1]]
        np.testing.assert_allclose(expected,self.p['ContrastModulationDraws'],atol=1e-14)
    def test_congruent_and_incongruent_signed_axes(self):
        for r in self.inter:
            if r['ROI']!='SNR':continue
            s=1 if r['VisualOrientation']==r['OptoOrientation'] else -1
            self.assertAlmostEqual(float(r['SignedVisualReferencedEstimate']),s*float(r['SignedOptoAlignedEstimate']),places=14)
    def test_unmatched_intermediates_are_retained_without_effects(self):
        rr=[r for r in self.neural if r['OptoRun'] and r['ContrastPercent'] in ('8','12','14')];self.assertEqual(len(rr),12)
        for r in rr:self.assertTrue(np.isnan(float(r['EffectiveOptoNet'])));self.assertTrue(np.isfinite(float(r['VisualPlusOptoProjection90Minus0'])))
    def test_saved_valid_counts_not_rebalanced(self):
        r=next(r for r in self.neural if r['Condition']=='V0/O90' and r['ContrastPercent']=='40')
        self.assertEqual(int(r['OptoNeuralN']),9);self.assertEqual(int(r['OptoBehaviorN']),10)
    def test_primary_net_attenuation_and_signed_claim_changed(self):
        self.assertTrue(np.all(self.p['ContrastModulation'][:,0,0]<0));sg=self.p['TargetAlignedSignedContrastModulation'].ravel()
        self.assertEqual((sg>0).tolist(),[False,True,True,False])
        d=self.p['TargetAlignedSignedContrastModulationDraws'].mean(axis=1);ci=np.quantile(d,[.025,.975]);self.assertLess(ci[0],0);self.assertGreater(ci[1],0)
    def test_old_r4_is_preserved_as_low_power(self):
        old=json.loads((ROOT/'neural-behavioral-bridge/januaryBridgeCombined.json').read_text());self.assertAlmostEqual(old['NetEstimate'],-.00602563988790093,places=14);self.assertGreater(old['SignedOptoAlignedCI95Low'],0)
    def test_full_l_scope_exclusion_and_saved_boundary_assignment(self):
        inv=rows(self.broot/'lBehaviorScopeInventory.csv');self.assertEqual(sum(r['FullLUsable']=='True' for r in inv),42)
        excluded=[r for r in inv if r['FullLUsable']=='False'];self.assertEqual([r['Session'] for r in excluded],['20230811R4'])
        for r in inv:self.assertEqual(int(r['FixedPowerBand']),1+sum(float(r['DeliveredPower_mW'])>c for c in self.bp['SavedFixedPowerBoundaries']))
    def test_full_merge_and_saved_aggregate_reproduction(self):
        self.assertEqual(self.bp['FullMergeReproductionError'],0);self.assertEqual(self.bp['MaxPCReproductionError'],0)
        self.assertTrue(self.bp['SavedAggregateCountReproduction']);self.assertEqual(self.bp['SelectedBlockCount'],20)
    def test_matlab_binning_rounding_and_no_contrast_interpolation(self):
        np.testing.assert_array_equal(matlab_round_positive([.5,1.5,2.5]),[1,2,3])
        x=np.array([[[0.,0.],[7.5,7.5]],[[0.,0.],[7.5,7.5]],[[0.,0.],[7.5,7.5]]]);y=np.full(x.shape,52.5)
        a=aggregate_native(x,y,[0,1]);self.assertEqual(set(a['con']),{0.,10.});self.assertEqual(a['con'][0.][:2],[42.,80.]);self.assertEqual(a['con'][10.][:2],[22.,40.])
    def test_behavior_measured_percentages_and_nominal_counts_are_not_confused(self):
        self.assertIn('not recovered raw trial',self.bp['HistoricalCountConvention'])
        rr=rows(self.broot/'lBehaviorSavedFits.csv');self.assertTrue(all(np.isnan(float(r['SignedChoiceMidpoint'])) for r in rr))
    def test_established_c0_double_weight_reproduces_saved_bias(self):
        self.assertAlmostEqual(established_weighted_mean(np.array([0,8,12,14,40]),np.array([40,55,20,20,5])),30)
        self.assertEqual(self.bp['EstablishedWeightedMeanReproductionError'],0)
        rr=rows(self.broot/'lFullUsableBlocks.csv');r=next(r for r in rr if r['Session']=='20240126R3');self.assertAlmostEqual(float(r['MeanBlockBiasingPP']),30)
    def test_full_power_targets_keep_dose_and_block_variability(self):
        rr=rows(self.broot/'lFullUsableSummary.csv');cc=[r for r in rr if r['PowerCluster'] in ('1','2','3')]
        self.assertEqual([int(r['Blocks']) for r in cc],[9,17,16]);self.assertTrue(np.all(np.diff([float(r['MeanBlockBiasingPP']) for r in cc])>0))
        self.assertTrue(all(float(r['SDBlockBiasingPP'])>0 for r in cc))
    def test_existing_model_normalization_and_calibration_guard(self):
        m=json.loads((OUT/'frozenComparisonValidation.json').read_text());self.assertLess(m['NormalizationReproductionError'],1e-12);self.assertTrue(m['NoFit']);self.assertTrue(m['NoArchitectureChange'])
        rr=rows(OUT/'r3FrozenSignedRescore.csv');q=[r for r in rr if r['ModelState']=='Reference Cluster2'];self.assertLess(float(q[0]['SignedRMSE6PhysicalEffects']),float(q[1]['SignedRMSE6PhysicalEffects']))
if __name__=='__main__':
    result=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(CanonicalTests))
    (OUT/'validation.json').write_text(json.dumps(dict(TestsRun=result.testsRun,Failures=len(result.failures),Errors=len(result.errors),NewFit=False,NewArchitecture=False),indent=2)+'\n',encoding='utf-8')
    sys.exit(not result.wasSuccessful())
