"""Targeted held-out calibration/observable/provenance tests;no optimizer."""
import sys,unittest,json,copy
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from januaryHeldOutTransport import OUT,R3,CAL,read_csv,validate_calibration_rows,metadata_value,joint_envelope
from januaryNativeOptoDecomposition import load_v5
class HeldOutTransportTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.audit=json.loads((OUT/'calibrationProvenance.json').read_text());cls.rows=read_csv(OUT/'neuralHeldOutTransport.csv');cls.mods=read_csv(OUT/'neuralHeldOutModulation.csv')
        cls.p3=load_v5(R3/'r3PooledC0.mat');cls.p11=load_v5(OUT/'r11TrialObservables.mat')
    def test_calibration_has_no_opto_leakage(self):
        rows=read_csv(CAL/'januaryBaselineCalibration.csv');validate_calibration_rows(rows)
        for change in [{'RunID':'20240126R3'},{'OptoActive':'1'},{'Eligible':'0'}]:
            bad=copy.deepcopy(rows);bad[0].update(change)
            with self.assertRaises(ValueError):validate_calibration_rows(bad)
    def test_calibration_condition_and_zero_preservation(self):
        rows=read_csv(OUT/'calibrationInputAudit.csv');self.assertEqual(len(rows),11);self.assertEqual(sum(float(q['StimCon'])==0 for q in rows),3)
        self.assertEqual(self.audit['OptoObservationsUsed'],0);self.assertFalse(self.audit['NetCalibration']);self.assertLess(self.audit['HistoricalReconstructionError'],1e-14)
    def test_metadata_numeric_is_not_decoded_as_char(self):
        self.assertEqual(metadata_value('baselineTS',np.array([0.,0.])),[0.,0.]);self.assertEqual(metadata_value('baselineTS',np.array([50],dtype=np.uint16)),'2')
    def test_unique_physical_zero_contrast_effects(self):
        rows=[q for q in self.rows if q['Run']=='3' and q['Observable']=='opto-aligned'];self.assertEqual(len(rows),6)
        zero=[q for q in rows if q['Contrast']=='0'];self.assertEqual(len(zero),2);self.assertTrue(all(q['VisualOrientation']=='undefined' and q['Congruency']=='undefined at C0' for q in zero))
    def test_intercept_cancels_in_delta(self):
        b=self.audit['Slope']
        for q in self.rows:
            self.assertAlmostEqual(float(q['CalibratedFrozenPrediction']),b*float(q['ModelRaw']),places=14)
            self.assertAlmostEqual(float(q['ResidualEmpiricalMinusPrediction']),float(q['Empirical'])-float(q['CalibratedFrozenPrediction']),places=14)
    def test_visual_and_opto_alignment(self):
        for q in [q for q in self.rows if q['Observable']=='visual-referenced']:
            p=next(z for z in self.rows if all(z[k]==q[k] for k in ['Run','Model','ModelPowerCluster','Condition']) and z['Observable']=='opto-aligned')
            s=1 if q['Congruency']=='congruent' else -1
            self.assertAlmostEqual(float(q['Empirical']),s*float(p['Empirical']),places=14)
            self.assertAlmostEqual(float(q['CalibratedFrozenPrediction']),s*float(p['CalibratedFrozenPrediction']),places=14)
    def test_ci_inclusion_and_residual_report(self):
        for q in self.rows:
            inside=float(q['CI95Low'])<=float(q['CalibratedFrozenPrediction'])<=float(q['CI95High'])
            self.assertEqual(q['PredictionInsideCI']=='True',inside)
    def test_primary_frozen_reproduction(self):
        old=[q for q in read_csv(R3/'r3FrozenModelPredictions.csv') if q['ModelState']=='Reference Cluster2']
        new=[q for q in self.mods if q['Run']=='3' and q['Primary']=='True']
        for a,b in zip(old,new):
            self.assertAlmostEqual(float(a['NetModulationModel']),float(b['NetModelRaw']),places=14)
            self.assertAlmostEqual(float(a['SignedModulationFrozenCalibrated']),float(b['SignedCalibratedPrediction']),places=14)
    def test_bootstrap_baseline_shared_exactly(self):
        for key in ['R2C0','R2C40V0','R2C40V90']:
            self.assertTrue(np.array_equal(self.p3[key+'TrialObservables'],self.p11[key+'TrialObservables']))
            self.assertTrue(np.array_equal(self.p3[key+'ResamplingPositions'],self.p11[key+'ResamplingPositions']))
    def test_r11_pooling_from_actual_trials(self):
        p=self.p11
        for t in (0,90):
            baseline=p['R2C0TrialObservables'][:,-1].mean();opto=p[f'R11C0T{t}TrialObservables'][:,-1].mean()
            self.assertAlmostEqual(float(p['SignedPooledC0Effect'].ravel()[t//90]),opto-baseline,places=14)
            ids=p[f'R11C0T{t}TrialIdentity'];self.assertEqual(len(ids),20);self.assertEqual(len(set(ids[:,1])),20);self.assertEqual(len(set(ids[:,2])),20)
    def test_r11_fixed_settings_and_support(self):
        m=json.loads((OUT/'r11Provenance.json').read_text());self.assertEqual(m['PooledCounts'],[24,20,20]);self.assertEqual(m['Seed'],4172605)
        self.assertTrue(m['SameSavedMasksCoregColumns']);self.assertTrue(m['SameSavedGaussianAreas1_64_74']);self.assertTrue(m['SameBitmapHashes'])
        self.assertEqual(m['Window'],'frames4:10;anchor1:3')
    def test_no_unsupported_cross_session_pooling(self):
        rows=read_csv(OUT/'neuralRunInventory.csv');eligible=[q for q in rows if q['Eligible']=='True']
        self.assertEqual({q['Session'] for q in eligible},{'20240126R3','20240126R4','20240126R11'})
        self.assertEqual(sum(q['FixedPowerBand']=='2' for q in eligible),1)
        self.assertTrue(all(q['NeuralProductExists']=='not inspected' for q in rows if q['Session'].startswith('202309')))
    def test_simultaneous_consistency_accounts_for_correlation(self):
        rng=np.random.RandomState(7);d=rng.normal(size=(5000,1))*np.array([[1,2,3]])
        a=joint_envelope([0,0,0],d,[0,0,0]);self.assertFalse(a['OutsideSimultaneous95Envelope'])
        z=joint_envelope([0,0,0],d,[10,20,30]);self.assertTrue(z['OutsideSimultaneous95Envelope'])
        scale=joint_envelope([0,0,0],d*4,[40,80,120]);self.assertAlmostEqual(z['MaxStudentizedResidual'],scale['MaxStudentizedResidual'],places=12)
    def test_feature_components_are_not_binary_roi_calibration(self):
        for q in self.mods:self.assertEqual(q['ComponentCalibration'],'none;model preferred feature channels are analogues,not empirical binary column ROIs')
if __name__=='__main__':
    result=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(HeldOutTransportTests))
    (OUT/'validation.json').write_text(json.dumps(dict(TestsRun=result.testsRun,Failures=len(result.failures),Errors=len(result.errors),NewFit=False,ArchitectureChanged=False),indent=2)+'\n')
    sys.exit(not result.wasSuccessful())