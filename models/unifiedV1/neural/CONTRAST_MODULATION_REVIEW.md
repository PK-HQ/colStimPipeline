# Contrast modulation of the signed orientation-selective opto effect

Completed 2026-10-03. Scientific review stop; no architecture expansion.

Each Delta is a matched-baseline signed orientation-projection effect:
R(patterned opto + visual) - R(matched baseline + visual), at the same visual orientation and contrast.
A = s_target * Delta, with T0=-1 and T90=+1.
Modulation = A_40 - A_0. This measures change in the orientation-selective bias component.

## Results

All values below except fractions are in 10^-4 dF/F. CSV/MAT retain raw dF/F.

| Visual | Target | Empirical | Bootstrap SE | Percentile 95% CI | Fraction draws >0 |
|---|---|---:|---:|---|---:|
| 0 | T0 | 0.7401 | 2.6202 | [-4.4235, 5.7904] | 0.6194 |
| 0 | T90 | 3.1507 | 2.5158 | [-1.9072, 8.0691] | 0.8936 |
| 90 | T0 | 3.1015 | 2.1977 | [-1.0172, 7.5856] | 0.9270 |
| 90 | T90 | 4.5925 | 4.0659 | [-3.3756, 12.4312] | 0.8742 |
| Simple mean | All four | 2.8962 | 1.1172 | [0.6928, 5.0429] | 0.9962 |

| Visual | Target | N0 | N1 | N2 | N3 |
|---|---|---:|---:|---:|---:|
| 0 | T0 | -0.3401 | -0.4977 | -0.1353 | -0.1945 |
| 0 | T90 | -0.0123 | -0.0161 | -0.0766 | -0.1102 |
| 90 | T0 | -0.0123 | -0.0161 | -0.0766 | -0.1101 |
| 90 | T90 | -0.3399 | -0.4974 | -0.1352 | -0.1945 |
| Simple mean | All four | -0.1761 | -0.2568 | -0.1059 | -0.1523 |

Empirical modulation is positive in 4/4 point estimates; N3 modulation is negative in 4/4.
Each individual interval crosses zero. The prespecified combined mean interval is positive;
4981/5000 existing bootstrap draws exceed zero. This supports positive combined contrast
modulation of the signed orientation-selective opto effect, whereas N3 predicts a small
negative modulation. Fractions are bootstrap frequencies, not posterior probabilities or calibrated p-values.

This is NOT total opto amplification, total neural amplification, or evidence of superadditivity.
Do not use this diagnostic by itself to justify model architecture expansion.
A separate matched-baseline common-mode / total-response analysis is required before claims
about optogenetic subadditivity or normalization. That analysis has NOT been started.

## Computation and validation

Used the existing 5000 saved eight-point bootstrap rows, applying one fixed linear contrast
matrix and taking the four-pair mean within each replicate. Original pairing, covariance,
shared-baseline cancellation, seed and condition provenance are preserved. No resampling,
fitting, objective surfaces, calibration, projection, bounds or model parameters changed.
SE uses sample standard deviation. Percentiles interpolate at (B-1)*p.
Inference is conditional on frozen calibration/maps and original trial sampling;
calibration uncertainty and cross-run drift are not newly estimated.
No GLS statistic substituted for the transparent prespecified mean.

Five new diagnostic regression tests passed: target alignment and mean, paired covariance
and shared-baseline cancellation, percentile/SE/strict-positive frequency, source identities
and input rejection, independent MAT Level-5 layout/header/column-order validation.
Saved-data runtime passed; bootstrap matrices in both source MAT files matched exactly,
saved model predictions/parameters matched CSV summaries, covariance transformation checked,
and all five source SHA256 hashes were unchanged. SVG rendered to PNG and visually inspected.
Existing accepted MATLAB numerical/graphics tests were not rerun.

## Checkpoint and files

Local checkpoint commit: 027f52e7400d5996faa9209965e8929aed9cf2c1
Local annotated tag: unifiedV1Phase-neural-constrained-fit
Branch: codex/unified-v1-phase. No push. Older protected tags unchanged.
Checkpoint includes only the prior validated neural-fit milestone. This diagnostic was scientifically reviewed and accepted on 2026-10-04. It is now checkpointed separately with its tests and documentation under the local tag unifiedV1Phase-signed-contrast-modulation.

Implementation: models/unifiedV1/neural/januaryContrastModulation.py
Tests: models/unifiedV1/neural/tests/testJanuaryContrastModulation.py
Input directory:
C:/Users/pt8363/.codex/visualizations/2026/10/03/01a1039d-e74e-7133-9bfb-73c23559d970/january-neural-fit
Output directory:
C:/Users/pt8363/.codex/visualizations/2026/10/03/01a1039d-e74e-7133-9bfb-73c23559d970/january-contrast-modulation

Outputs: januaryContrastModulation.csv, januaryContrastModulation.mat,
januaryContrastModulationProvenance.json, januaryContrastModulation.svg,
januaryContrastModulation.png, januaryContrastModulationReview.md,
januaryContrastModulationValidation.txt.
MAT contains all 5000x5 transformed draws, the 8x5 contrast matrix, summaries,
model predictions, covariance and source condition IDs. JSON contains hashes and provenance.
No additional MATLAB command is required. Stop for scientific review.
