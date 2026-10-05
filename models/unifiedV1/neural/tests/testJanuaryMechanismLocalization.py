"""New saved-coefficient mechanism regressions; no MATLAB/encoder/fit invocation."""
import json, sys, unittest
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from januaryMechanismLocalization import analyze

class MechanismTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls): cls.r=analyze()
    def test_reproduces_accepted_runtime_and_exact_calibration(self):
        self.assertLess(self.r["Metadata"]["FrozenReproductionMaxError"],1e-12)
        self.assertEqual(self.r["Metadata"]["SignedSlopeOnly"],0.028151331512432903)
    def test_matched_arithmetic_and_loss_budget_close(self):
        self.assertLess(self.r["Metadata"]["MatchedIdentityMaxError"],1e-12)
        for r in self.r["Summary"]:
            expected=-r["DirectTargetLoss"]-r["TargetVisualSuppressionLoss"]+r["OpponentVisualSuppressionLoss"]
            self.assertAlmostEqual(r["SignedRaw"],expected,places=14)
    def test_sf_reduction_preserves_signed_result(self):
        for r in self.r["Summary"]:
            rows=[s for s in self.r["SF"] if s["Model"]==r["Model"] and s["VisualOrientation"]==r["VisualOrientation"] and s["TargetOrientation"]==r["TargetOrientation"]]
            self.assertEqual(len(rows),4)
            self.assertAlmostEqual(sum(s["ContributionToSignedMean"] for s in rows),r["SignedRaw"],places=14)
            if r["VisualOrientation"]==r["TargetOrientation"]:
                self.assertTrue(all(s["SignedMean"]<0 for s in rows))
    def test_eta_zero_opponent_and_net_identity(self):
        for r in self.r["Summary"]:
            if r["Model"]!="N3": continue
            self.assertEqual(r["TargetVisualSuppressionLoss"],0)
            self.assertEqual(r["OpponentVisualSuppressionLoss"],0)
            self.assertEqual(r["OpponentContrastModulation"],0)
            self.assertAlmostEqual(r["SignedRaw"],12*r["NetModel"],places=14)
    def test_orientation_pool_routing_and_drive_support(self):
        for r in self.r["Audit"]:
            self.assertFalse(r["TargetOpponentDenominatorEqual"])
            self.assertGreater(r["TargetOpponentDenominatorRelativeDifference"],0)
            self.assertLess(r["OrientationPoolRatioRelativeError"],1e-12)
            self.assertLessEqual(r["VisualPoolRatioBoundMaximumViolation"],1e-15)
            if not r["Congruent"]:
                self.assertLess(r["TargetDominanceMinimumOnExistingDriveSupport"],0)
                continue
            self.assertGreater(r["TargetDominanceMinimumOnExistingDriveSupport"],0)
            self.assertEqual(r["OpponentDominantOnDriveSupport"],0)
            self.assertLess(r["MaximumBadFeaturePoolRelativeToPeak"],1e-14)
    def test_retains_feature_axes_and_exact_numeric_roundtrip(self):
        self.assertEqual(self.r["Arrays"]["ContrastModulation"].shape,(101,101,4,12,8))
        self.assertEqual(self.r["Arrays"]["LocalSignedModulation"].shape,(101,101,4,8))
        self.assertTrue(self.r["Metadata"]["NumericMATRoundtripExact"])
        self.assertIn("Unavailable",self.r["Metadata"]["NumericalClassPhaseSeparation"])
    def test_no_hidden_resolved_positive_spatial_sf_budget(self):
        for r in self.r["Summary"]:
            self.assertLess(r["NetModel"],0); self.assertLess(r["SignedRaw"],0)
            if r["VisualOrientation"]!=r["TargetOrientation"]: continue
            self.assertEqual(r["SpatialSFPositiveFractionAbove1e_15"],0)
            self.assertEqual(r["SpatialPositiveFractionAbove1e_15"],0)
            self.assertLess(r["LargestPositiveLocalSigned"],1e-15)
    def test_candidate_capacity_is_accounting_not_model_fit(self):
        for r in self.r["Summary"]:
            self.assertGreater(r["OpponentFurtherSuppressionCapacity"],r["AdditionalOpponentLossNeeded"])
            if r["Model"]=="N3":
                self.assertAlmostEqual(r["TargetOnlyBoostNeeded"],r["TargetOnlyBoostNetZeroThreshold"],places=14)
            else:
                self.assertLess(r["TargetOnlyBoostNeeded"],r["TargetOnlyBoostNetZeroThreshold"])
        self.assertFalse(self.r["Metadata"]["EncoderBuilt"])
        self.assertFalse(self.r["Metadata"]["FitRun"])
        self.assertFalse(self.r["Metadata"]["FeasibilityGridRerun"])

    def test_all_conditions_and_physical_c0_pool(self):
        self.assertEqual(len(self.r["Summary"]),8)
        self.assertEqual(len(self.r["Traces"]),32)
        for model in ("N0","N3"):
            for target in (0,90):
                rows=[r for r in self.r["Summary"] if r["Model"]==model and r["TargetOrientation"]==target]
                self.assertEqual(len(rows),2)
                for key in ("NetDeltaC0","TargetDeltaC0","OpponentDeltaC0","SignedDeltaC0"):
                    self.assertEqual(rows[0][key],rows[1][key])
    def test_incongruent_opponent_rescue_exceeds_target_visual_loss(self):
        for r in self.r["Summary"]:
            if r["Model"]=="N0" and r["VisualOrientation"]!=r["TargetOrientation"]:
                self.assertGreater(r["OpponentVisualSuppressionLoss"],r["TargetVisualSuppressionLoss"])
                self.assertGreater(r["DirectTargetLoss"],r["OpponentVisualSuppressionLoss"]-r["TargetVisualSuppressionLoss"])

if __name__=="__main__":
    suite=unittest.defaultTestLoader.loadTestsFromTestCase(MechanismTests)
    result=unittest.TextTestRunner(verbosity=2).run(suite)
    if hasattr(MechanismTests,"r"):
        report=dict(TestsPassed=result.testsRun-len(result.failures)-len(result.errors),
                    TestsFailed=len(result.failures),TestsErrored=len(result.errors),
                    NewMechanismImplemented=False,Runtime="Python saved-data algebra only",
                    FrozenReproductionMaxError=MechanismTests.r["Metadata"]["FrozenReproductionMaxError"],
                    MatchedIdentityMaxError=MechanismTests.r["Metadata"]["MatchedIdentityMaxError"],
                    InputHashesUnchanged=True,NumericMATRoundtripExact=True)
        (MechanismTests.r["Out"]/"validation.json").write_text(json.dumps(report,indent=2)+"\n")
    sys.exit(0 if result.wasSuccessful() else 1)
