"""Targeted January31 provenance-stop tests. No MATLAB/model/bootstrap calls."""
import copy, json, sys, unittest
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from january31VisualCalibrationTransport import (OUT,DATA,PREVIOUS,A,B,read_csv,metrics,
    require_coordinate_chain,validate_affine,read_saved_affine,rank_average)
from januaryNativeOptoDecomposition import load_v5,trial_lists,hash_file

class January31TransportTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.audit=json.loads((OUT/'jan31ProvenanceAudit.json').read_text())
        cls.comparison=read_csv(OUT/'visualCalibrationTransport.csv')
        cls.residuals=read_csv(OUT/'visualCalibrationConditionResiduals.csv')
        cls.conditions=read_csv(OUT/'jan31Conditions.csv')
        cls.ts=load_v5(DATA/'run2/M28D20240131R2TS.mat',{'TS'})['TS']

    def test_missing_grid_binding_stops_projection(self):
        with self.assertRaisesRegex(ValueError,'PROVENANCE INSUFFICIENT'):
            require_coordinate_chain(self.audit)
        self.assertFalse(self.audit['EmpiricalProjectionComputed'])
        self.assertFalse(self.audit['Jan31FrozenForwardComputed'])

    def test_partial_chain_cannot_be_rescued_by_equal_geometry(self):
        a=copy.deepcopy(self.audit)
        a['CoordinateLinks']['R2SessionGreenBinding']['Supported']=True
        a['CoordinateLinks']['ReferenceToR2TransformBinding']['Supported']=True
        with self.assertRaisesRegex(ValueError,'GreenToNativeGridBinding'):require_coordinate_chain(a)

    def test_affine_rejects_wrong_shape_direction_convention_and_singularity(self):
        for t in (np.ones((2,3)),np.zeros((3,3)),np.array([[1,0,1],[0,1,0],[0,0,1]]),np.eye(3)*np.nan):
            with self.assertRaises(ValueError):validate_affine(t)
        t=np.array([[1,0,0],[0,1,0],[3,-4,1]])
        np.testing.assert_array_equal(validate_affine(t),t)

    def test_actual_typed_affine_is_saved_january31_identity(self):
        np.testing.assert_array_equal(read_saved_affine(DATA/'transformParams.mat'),np.eye(3))
        self.assertFalse(self.audit['Jan26TransformReused'])
        self.assertFalse(self.audit['NewRegistrationEstimated'])
        self.assertEqual(hash_file(DATA/'transformParams.mat'),self.audit['SourcesSHA256'][str(DATA/'transformParams.mat')])

    def test_saved_trial_mapping_matches_all_exported_identities(self):
        slices,original=trial_lists(self.ts,110)
        expected=[(c,int(s),int(t)) for c in slices for s,t in zip(slices[c],original[c])]
        rows=read_csv(OUT/'jan31SavedValidTrialIdentity.csv')
        actual=[(int(q['Condition']),int(q['DataTrialSlice']),int(q['OriginalTSTrial'])) for q in rows]
        self.assertEqual(actual,expected);self.assertEqual(len(set(x[1] for x in actual)),110)
        self.assertEqual([len(slices[c]) for c in slices],[10]*11)

    def test_trial_identity_mismatch_is_rejected_without_outcome_selection(self):
        ts=copy.deepcopy(self.ts)
        ts['Header']['Index']['iValidBLKTrialCond'][0]=ts['Header']['Index']['iValidBLKTrialCond'][0]+1
        with self.assertRaisesRegex(ValueError,'identity mismatch'):trial_lists(ts,110)
        ts=copy.deepcopy(self.ts)
        for row in ts['Trial']['Items']:row['Outcome']=np.array([[-99]])
        slices,_=trial_lists(ts,110)
        self.assertEqual(sum(map(len,slices.values())),110)

    def test_actual_window_native_grid_and_counts_preserved(self):
        a=self.audit
        self.assertEqual(a['NativeGeometry'],[512,512,110]);self.assertEqual(a['OriginalTSTrials'],144)
        self.assertEqual(a['SavedFramesIntegration'],list(range(4,11)))
        self.assertEqual(a['SavedFramesAnchor'],[1,2,3]);self.assertEqual(a['SavedFramesNormalization'],[1,2,3])
        self.assertEqual(a['FrameRate'],20);self.assertEqual(a['ConditionTrialCounts'],[10]*11)

    def test_exact_january31_contrasts_without_interpolation_or_opto(self):
        self.assertEqual([float(q['Contrast']) for q in self.conditions],[0,0,8,11,15,40,0,8,11,15,40])
        self.assertEqual([int(q['VisualOrientation']) for q in self.conditions],[0]*6+[90]*5)
        self.assertTrue(all(q['ProjectorImage'].endswith('Dot0125P00000L000HTInf.bmp') for q in self.conditions[1:]))
        self.assertFalse(self.audit['OptoNeuralDataUsed'])

    def test_fixed_coefficients_and_prior_predictions_are_preserved(self):
        old=json.loads((PREVIOUS/'calibrationProvenance.json').read_text())
        self.assertEqual((self.audit['Intercept'],self.audit['Slope']),(old['Intercept'],old['Slope']))
        self.assertEqual((A,B),(old['Intercept'],old['Slope']))
        for q in self.residuals:
            if q['RunID']=='20240126R2':
                self.assertAlmostEqual(float(q['CalibratedFrozenPrediction']),A+B*float(q['ModelRaw']),places=14)
                self.assertAlmostEqual(float(q['ResidualEmpiricalMinusPrediction']),float(q['Empirical'])-float(q['CalibratedFrozenPrediction']),places=14)
        self.assertFalse(self.audit['CalibrationChanged']);self.assertFalse(self.audit['PostHocAffineFit'])

    def test_comparison_reproduces_accepted_original_and_donor_metrics(self):
        prior=read_csv(PREVIOUS/'baselineFrozenTransport.csv')
        for cluster in (1,2):
            expected=metrics([q for q in prior if int(q['ModelPowerCluster'])==cluster])
            row=self.comparison[cluster-1]
            for k,v in expected.items():self.assertAlmostEqual(float(row[k]),v,places=14)
        self.assertAlmostEqual(float(self.comparison[0]['RMSE']),0.000271775340947249,places=14)
        self.assertAlmostEqual(float(self.comparison[1]['RMSE']),0.0014803553086572155,places=14)

    def test_blocked_rows_do_not_fabricate_transport_results(self):
        row=self.comparison[2];self.assertEqual(row['Evaluated'],'False');self.assertEqual(int(row['N']),0)
        self.assertEqual(int(row['AvailableConditions']),11)
        for k in ('Pearson','Spearman','RMSE','MAE','SignAgreement','ResidualMean'):self.assertTrue(np.isnan(float(row[k])))
        rows=[q for q in self.residuals if q['RunID']=='20240131R2'];self.assertEqual(len(rows),11)
        for q in rows:
            for k in ('Empirical','ModelRaw','CalibratedFrozenPrediction','ResidualEmpiricalMinusPrediction'):self.assertTrue(np.isnan(float(q[k])))
        self.assertEqual(json.loads((OUT/'decision.json').read_text())['Decision'],'C. PROVENANCE INSUFFICIENT')

    def test_rank_ties_and_signed_reference_convention(self):
        np.testing.assert_array_equal(rank_average([2,1,2,3]),[2.5,1,2.5,4])
        a=self.audit;self.assertEqual((a['ZeroIndex'],a['NinetyIndex']),(1,7))
        self.assertEqual(a['OrientationLabels'],list(range(0,180,15)))
        self.assertEqual(a['ReferenceMaskPixels'],88413);self.assertEqual(a['SavedSummaryMasksEqualReference'],[True,True])
        self.assertEqual(a['Crop'],[1,1,512,512])

    def test_old_preview_reference_does_not_authorize_new_session_registration(self):
        self.assertIn('20240126',self.audit['R2CameraPreviewReferenceFiles'][0])
        self.assertIn('GUI reference CData',self.audit['CameraPreviewReferenceRole'])
        self.assertFalse(self.audit['CoordinateLinks']['R2SessionGreenBinding']['Supported'])
        self.assertFalse(self.audit['TransformFileHasSourceTargetImageNames'])
        self.assertTrue(self.audit['ForwardInverseSame'])

if __name__=='__main__':
    result=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(January31TransportTests))
    (OUT/'validation.json').write_text(json.dumps(dict(TestsRun=result.testsRun,Failures=len(result.failures),Errors=len(result.errors),
        NewMATLABCode=False,NewFitting=False,NewBootstrap=False,ScientificDecision='C. PROVENANCE INSUFFICIENT'),indent=2)+'\n')
    sys.exit(not result.wasSuccessful())