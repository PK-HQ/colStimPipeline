"""Bridge reference-frame, exact-matching, provenance and saved-output checks."""
import csv,json,math,sys,unittest
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from januaryNeuralBehavioralBridge import OUT,POOLED,visual_components,orient_sign,pool_behavior,choice_shift,wilson
from januaryNativeOptoDecomposition import load_v5

def read(name):
    with (OUT/name).open(newline='',encoding='utf-8-sig') as f:return list(csv.DictReader(f))
class BridgeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows=read('januaryNeuralBehavioralBridge.csv');cls.interaction=read('januaryBridgeInteraction.csv')
        cls.behavior=read('januaryBridgeBehavior.csv');cls.trials=read('januaryBridgeTrialProvenance.csv')
        cls.meta=json.loads((OUT/'januaryBridgeProvenance.json').read_text())
    def test_visual_reference_frame_does_not_follow_opto_pattern(self):
        self.assertEqual(visual_components(3,1,0),(3,1,2))
        self.assertEqual(visual_components(3,1,90),(1,3,-2))
        self.assertTrue(all(math.isnan(x) for x in visual_components(3,1,None)))
        for r in self.interaction:
            if r['ROI']!='SNR':continue
            actual=float(r['SignedVisualReferencedEstimate']);opto=float(r['SignedOptoAlignedEstimate'])
            self.assertAlmostEqual(actual,opto*(1 if r['Congruency']=='congruent' else -1),places=14)
    def test_pooling_uses_counts_not_means_and_keeps_patterns_separate(self):
        records=[dict(Run=4,Contrast=0,NominalVisual=0,Opto=0,N=2,Choice90=0,Condition=3),
                 dict(Run=4,Contrast=0,NominalVisual=90,Opto=0,N=8,Choice90=8,Condition=13),
                 dict(Run=4,Contrast=0,NominalVisual=0,Opto=90,N=3,Choice90=1,Condition=4)]
        pooled=pool_behavior(records)
        self.assertEqual(pooled[4,None,0,0]['N'],10)
        self.assertEqual(pooled[4,None,0,0]['Choice90'],8)
        self.assertEqual(pooled[4,None,0,90]['N'],3)
    def test_no_matched_intermediate_contrast_imputation(self):
        for r in self.rows:
            c=float(r['ContrastPercent'])
            if r['OptoRun'] and c not in (0,40):
                self.assertEqual(int(r['BaselineNeuralN']),0)
                self.assertTrue(math.isnan(float(r['EffectiveOptoNet'])))
                self.assertTrue(math.isnan(float(r['BehaviorChoiceBiasTowardOptoPP'])))
                self.assertTrue(math.isfinite(float(r['VisualPlusOptoNet'])))
    def test_c0_is_undefined_and_unequal_neural_behavior_counts_are_retained(self):
        low=[r for r in self.rows if r['ContrastPercent']=='0' and r['OptoRun']]
        self.assertEqual(len(low),2)
        for r in low:
            self.assertTrue(math.isnan(float(r['VisualOrientation'])))
            self.assertEqual(r['Congruency'],'undefined at C0')
            self.assertTrue(math.isnan(float(r['EffectiveOptoIso'])))
            self.assertEqual(int(r['BaselineNeuralN']),24)
            self.assertEqual(int(r['OptoBehaviorN']),20)
            self.assertEqual(int(r['OptoNeuralN']),19 if r['OptoOrientation']=='0' else 20)
    def test_actual_choice_direction_and_nonzero_ceiling_uncertainty(self):
        low={r['OptoOrientation']:r for r in self.rows if r['ContrastPercent']=='0' and r['OptoRun']}
        self.assertAlmostEqual(float(low['0']['BehaviorChoiceBiasTowardOptoPP']),25)
        self.assertAlmostEqual(float(low['90']['BehaviorChoiceBiasTowardOptoPP']),-35)
        for r in self.rows:
            if r['ContrastPercent']=='40' and r['OptoRun']:
                self.assertEqual(float(r['BehaviorChoiceBiasTowardOptoPP']),0)
                self.assertLess(float(r['BehaviorChoiceBiasCI95LowPP']),0)
                self.assertGreater(float(r['BehaviorChoiceBiasCI95HighPP']),0)
        self.assertGreater(wilson(0,10)[1],0)
        self.assertLess(wilson(10,10)[0],1)
    def test_opto_axis_choice_conversion(self):
        o=dict(N=10,Choice90=7);b=dict(N=10,Choice90=5)
        a=choice_shift(o,b,90);c=choice_shift(o,b,0)
        self.assertAlmostEqual(a['BehaviorChoiceBiasTowardOptoPP'],20)
        self.assertAlmostEqual(c['BehaviorChoiceBiasTowardOptoPP'],-20)
        self.assertAlmostEqual(a['BehaviorChoiceBiasCI95LowPP'],-c['BehaviorChoiceBiasCI95HighPP'])
    def test_native_counts_and_unique_trial_identity(self):
        keys=[(r['Run'],r['DataTrialSlice']) for r in self.trials]
        self.assertEqual(len(keys),len(set(keys)))
        for r in self.trials:
            self.assertGreater(int(r['OriginalTSTrial']),0)
            self.assertTrue(all(math.isfinite(float(r[k])) for k in ('SNRNet','SNRColumn0','SNRColumn90')))
        self.assertLess(self.meta['NativeEndpointAgreementMaxError'],1e-12)
        self.assertLess(self.meta['BehavioralSummaryAgreementMaxError'],1e-10)
    def test_effect_subtraction_and_component_interaction_close(self):
        for r in self.rows:
            if r['OptoRun'] and r['MatchedStatus']=='exact physical contrast match':
                for metric in ('Net','Column0','Column90'):
                    self.assertAlmostEqual(float(r['EffectiveOpto'+metric]),float(r['VisualPlusOpto'+metric])-float(r['VisualOnly'+metric]),places=14)
                if r['ContrastPercent']=='40':
                    self.assertAlmostEqual(float(r['InteractionIsoMinusOrtho']),float(r['InteractionIso'])-float(r['InteractionOrtho']),places=14)
    def test_combined_interval_uses_saved_shared_covariance(self):
        p=load_v5(POOLED/'januaryPooledSummary.mat')
        full=load_v5(POOLED/'januaryPooledC0.mat',{'ContrastModulationDraws','TargetAlignedSignedContrastModulationDraws'})
        draws=full['ContrastModulationDraws'][:,:,0,0].mean(axis=1)
        combined=json.loads((OUT/'januaryBridgeCombined.json').read_text())
        expected=np.quantile(draws,[.025,.975])
        np.testing.assert_allclose(expected,[combined['NetCI95Low'],combined['NetCI95High']],rtol=0,atol=1e-15)
        self.assertLess(combined['NetCI95High'],0)
        self.assertGreater(combined['SignedOptoAlignedCI95Low'],0)
    def test_signed_states_keep_absolute_visual_and_opto_axes_distinct(self):
        for r in self.rows:
            if not r['OptoRun'] or r['MatchedStatus']!='exact physical contrast match':continue
            raw=float(r['EffectiveOptoProjection90Minus0']);o=int(float(r['OptoOrientation']))
            self.assertAlmostEqual(float(r['EffectiveOptoSignedOptoAligned']),raw*orient_sign(o),places=14)
            if r['ContrastPercent']=='0':
                self.assertTrue(math.isnan(float(r['EffectiveOptoSignedVisualReferenced'])))
            else:
                v=int(float(r['VisualOrientation']))
                self.assertAlmostEqual(float(r['EffectiveOptoSignedVisualReferenced']),raw*orient_sign(v),places=14)
    def test_established_within_block_bias_matches_actual_choice_difference(self):
        bykey={(r['VisualOrientation'],r['ContrastPercent'],r['OptoOrientation']):r for r in self.behavior if r['Run']=='4'}
        for r in read('januaryBridgePatternBias.csv'):
            v,c=r['VisualOrientation'],r['ContrastPercent']
            p0=float(bykey[v,c,'0']['Choice90Percent']);p90=float(bykey[v,c,'90']['Choice90Percent'])
            self.assertAlmostEqual(float(r['PatternChoiceDifferencePP']),p90-p0,places=12)
            if c!='0':
                con=(100-p0) if v=='0' else p90
                incon=(100-p90) if v=='0' else p0
                self.assertAlmostEqual(float(r['PatternChoiceDifferencePP']),con-incon,places=12)
        c0=next(r for r in read('januaryBridgePatternBias.csv') if r['ContrastPercent']=='0')
        self.assertEqual(c0['CongruencyDefined'],'False')
        self.assertAlmostEqual(float(c0['PatternChoiceDifferencePP']),-10)
    def test_guardrails_and_roi_hierarchy(self):
        self.assertFalse(self.meta['NewFit']);self.assertFalse(self.meta['NewBootstrap'])
        self.assertEqual(self.meta['ExactMatchedContrasts'],[0,40])
        self.assertEqual(self.meta['SavedBootstrapSeed'],4172603)
        self.assertEqual({r['ROI'] for r in self.interaction},{'SNR','Historical local aperture','Contour-1 sensitivity'})

if __name__=='__main__':
    result=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(BridgeTests))
    report=dict(TestsPassed=result.testsRun-len(result.failures)-len(result.errors),TestsFailed=len(result.failures),TestsErrored=len(result.errors),
        Runtime='Python native saved-valid means and read-only saved-output checks',ModelFit=False,DecoderFit=False,NewArchitecture=False)
    (OUT/'validation.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    sys.exit(0 if result.wasSuccessful() else 1)
