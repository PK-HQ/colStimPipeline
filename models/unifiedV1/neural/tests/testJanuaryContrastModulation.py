"""Runtime regressions for the saved-draw diagnostic only."""
import math
from pathlib import Path
import struct
import sys
import tempfile
import unittest
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from januaryContrastModulation import contrast_matrix, summarize, write_mat_v5


def identities():
    return [
        {"PointID": str(i+1), "VisualOrientation": str(v), "Contrast": str(c), "Target": t}
        for i, (v,c,t) in enumerate([
            (0,0,"T0"), (0,0,"T90"), (0,40,"T0"), (0,40,"T90"),
            (90,0,"T0"), (90,0,"T90"), (90,40,"T0"), (90,40,"T90"),
        ])
    ]


class ContrastModulationTests(unittest.TestCase):
    def test_target_sign_and_mean(self):
        point = np.array([-1.,1.,-3.,4.,-2.,3.,-4.,8.])
        models = np.column_stack([point*k for k in (0, .5, 1, 2)])
        draws = np.tile(point, (5,1))
        result = summarize(draws, point, models, identities())
        np.testing.assert_array_equal(result["empirical"], [2,3,2,5,3])
        np.testing.assert_array_equal(result["predictions"][:,3], [4,6,4,10,6])
        np.testing.assert_array_equal(result["fraction_positive"], np.ones(5))
        np.testing.assert_array_equal(result["se"], np.zeros(5))

    def test_same_replicate_covariance_and_baseline_cancellation(self):
        # Shared baseline uncertainty has opposite signs for the two aligned
        # targets and cancels exactly in the transparent four-pair mean.
        baseline = np.arange(24, dtype=float).reshape(6,4)
        draws = np.column_stack([-baseline[:,0], -baseline[:,0],
                                 -baseline[:,1], -baseline[:,1],
                                 -baseline[:,2], -baseline[:,2],
                                 -baseline[:,3], -baseline[:,3]])
        result = summarize(draws, np.zeros(8), np.zeros((8,4)), identities())
        np.testing.assert_array_equal(result["draws"][:,4], np.zeros(6))
        self.assertEqual(result["fraction_positive"][4], 0)
        self.assertEqual(result["zero_count"][4], 6)
        np.testing.assert_allclose(result["covariance"],
            result["matrix"].T @ np.cov(draws,rowvar=False) @ result["matrix"], atol=1e-12)

    def test_percentile_se_and_strict_positive_fraction(self):
        draws = np.zeros((4,8)); draws[:,2] = [1,0,-1,-2]
        result = summarize(draws, np.zeros(8), np.zeros((8,4)), identities())
        np.testing.assert_allclose(result["ci"][0], [-.925,1.925], atol=1e-15)
        self.assertAlmostEqual(result["se"][0], math.sqrt(5/3))
        self.assertEqual(result["fraction_positive"][0], .5)
        self.assertEqual(result["zero_count"][0], 1)

    def test_identity_order_and_rejection(self):
        original = identities()
        np.testing.assert_array_equal(contrast_matrix(original[::-1]), contrast_matrix(original))
        bad = identities(); bad[0]["PointID"] = "2"
        with self.assertRaises(ValueError):
            contrast_matrix(bad)
        bad = identities(); bad[0]["Contrast"] = "40"
        with self.assertRaises(ValueError):
            contrast_matrix(bad)
        with self.assertRaises(ValueError):
            summarize(np.full((5,8), np.nan), np.zeros(8), np.zeros((8,4)), original)

    def test_mat_numeric_export_layout(self):
        # Independently inspect MATLAB Level-5 header, tags and column order.
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)/"diagnostic.mat"
            value = np.array([[1.,2.,3.],[4.,5.,6.]])
            write_mat_v5(path, {"Known": value})
            data = path.read_bytes()
            self.assertEqual(data[124:128], b"\0\1IM")
            kind, length = struct.unpack_from("<II", data, 128)
            self.assertEqual(kind, 14); payload = data[136:136+length]
            def element(offset):
                tag, size = struct.unpack_from("<II", payload, offset)
                return tag, payload[offset+8:offset+8+size], offset+8+((size+7)//8)*8
            tag, flags, pos = element(0)
            self.assertEqual((tag,struct.unpack("<II",flags)), (6,(6,0)))
            tag, dims, pos = element(pos)
            self.assertEqual((tag,struct.unpack("<ii",dims)), (5,(2,3)))
            tag, label, pos = element(pos); self.assertEqual((tag,label),(1,b"Known"))
            tag, numbers, pos = element(pos)
            self.assertEqual(tag,9)
            self.assertEqual(struct.unpack("<6d",numbers), (1,4,2,5,3,6))


if __name__ == "__main__":
    unittest.main(verbosity=2)
