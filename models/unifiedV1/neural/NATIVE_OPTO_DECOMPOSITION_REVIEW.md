Current status (2026-10-04): the pooled-C0 correction is COMPLETE; see POOLED_C0_REVIEW.md for current numbers and uncertainty. Fixation-marker size is disregarded; authoritative frames4:10 are unchanged. The results below use separate nominal C0 labels and remain historical.

# January native matched-baseline opto decomposition — scientific review

Completed 2026-10-04; new milestone UNCOMMITTED. Stop for empirical scientific review.

Primary result: the SNR net opto increment has negative 40%-minus-0% modulation in 4/4
point estimates. Both visual-0 intervals exclude zero; both visual-90 intervals cross zero.
The unweighted four-pair SNR mean is -0.00610946 dF/F, SE 0.00280723,
percentile95 [-0.01153177,-0.00049008], fraction below zero 0.9844.
This is consistent with contrast-dependent attenuation of the matched-baseline net
increment in these runs. It is not proof of a normalization mechanism.

## Provenance discrepancy resolved before response analysis

January R4 is datastruct entry113 / analysisBlockID position36.
exptListBiasingFullChip.m entry113 defines date20240126, run4, contours[74,64].
The [53,63] settings in the inspected script belong to February2 entries120-122
(date20240202), not January R4. Block36 and experiment entry113 are different indices.
The available evidence indicates an entry/date discrepancy, not a setupEnv override.
If a different local script was consulted, its contents are not established here.

setupEnv runs the requested experiment-list script and returns datastruct; it does not
remap contour values. utils/loadBitmapData.m copies datastruct(currentBlockID).gaussianContourLevel
into bitmapData.gaussianContourLevel(1,:,blockID), replicating scalars across targets.
convertForProjectorGPT.m takes each target's saved selector; isolateColumns multiplies
the independent camera-space column bitmap by imagingData.gaussfit(1,k,blockID).area.
The exporter places that selector in the Cxx suffix.

Prefer acquisition evidence: saved R4 TS names explicitly reference the January
O00000HE0016G075S00100C74.bmp and O09000HE0016G080S00100C64.bmp products.
Prior accepted linkage verified exact hashes across repository, acquisition archive
and R4 clones. Later full/final saved summaries both store [74,64] for block36.
Thus historical T0=74, T90=64; no 53/63 contour substituted.

The later saved columnarbitmapTFcamspace is a 0-255 reverse-projected acquisition bitmap
from the proj2cam branch of convertForProjectorGPT2, NOT an exact pre-projector
coregistered-column-times-contour array. No claim of exact pixel equality is made.
It was not used to derive an ROI and no projector BMP/new mapping was introduced.

## Gaussian contour semantics (source inspected; no fitting run)

Exact source:
\\172.17.49.6\data\users\PK\corePipeline\FEXfunctions\nootz\fit2Dgaussian.m

Its first input is nContourLevels. It calls contour(maskedGaussianFit,nContourLevels),
reads LevelList, and saves area = maskedGaussianFit > contourLevels(k) for k=1:nContourLevels.
Therefore gaussianContourLevelMax=200 is the NUMBER of generated contour levels;
it is not a selected full/outer ROI index.
Increasing k raises the saved threshold and shrinks area. All 200 saved masks are nested.
Index1 is the broadest saved positive-threshold contour (106666 pixels);
index200 is the smallest (210 pixels), with an empty 0-degree column submask.
No saved index explicitly represents an unthresholded full Gaussian support.

Primary: exact unmodified imagingData.mask(:,:,36), 107052 pixels.
Secondary: saved target-specific contours74/64, respectively41194/46958 pixels.
Optional sensitivity: saved contour1, clearly labelled SensitivityOuterContour1.
All selected masks match original gaussianFit.mat ROIMaskgaussian areas exactly.
Both local contours lie inside contour1 inside SNR. No refit, area clipping or new mask.
Column populations use independently saved columnarbitmapCoreg(:,:,:,36)>0.5,
the fixed historical demoBuildDesignedTarget rule. No response-dependent threshold.
The original nonoverlap column definitions reproduce M28S20240126P2.mat.
Same-index masks are applied identically to native R2/R4 maps; maps are never filtered/warped.

## Numerical results

All effect/SE/interval table values below are in **10^-3 dF/F**.
CSV and MAT retain raw dF/F. Figures use 10^-4 units, as labelled.
Fractions are descriptive frequencies of the existing-plan trial bootstrap, not
posterior probabilities or calibrated p-values. Congruency at 0% is nominal.

### Primary SNR eight matched effects
| Visual | Target | Contrast | Congruency | DeltaNet | Delta0 | Delta90 | DeltaTarget | DeltaOpponent |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | T0 | 0 | congruent | 5.5677 | 5.6143 | 6.0575 | 5.6143 | 6.0575 |
| 0 | T0 | 40 | congruent | -5.2160 | -4.9440 | -5.6704 | -4.9440 | -5.6704 |
| 0 | T90 | 0 | incongruent | 4.5563 | 4.2580 | 6.0844 | 6.0844 | 4.2580 |
| 0 | T90 | 40 | incongruent | -5.0693 | -5.8212 | -4.6349 | -4.6349 | -5.8212 |
| 90 | T0 | 0 | incongruent | -3.7766 | -3.7026 | -4.3980 | -3.7026 | -4.3980 |
| 90 | T0 | 40 | incongruent | -6.4731 | -5.7388 | -7.8153 | -5.7388 | -7.8153 |
| 90 | T90 | 0 | congruent | -1.9459 | -2.1342 | -1.9581 | -1.9581 | -2.1342 |
| 90 | T90 | 40 | congruent | -3.2779 | -3.8873 | -2.4615 | -2.4615 | -3.8873 |

### Primary SNR net modulation

| Visual | Target | Congruency | ModulationNet | SE | 95% CI | Fraction >0 | Fraction <0 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | T0 | congruent | -10.7837 | 5.0341 | [-20.7362, -0.7501] | 0.0168 | 0.9832 |
| 0 | T90 | incongruent | -9.6256 | 4.6108 | [-18.6312, -0.7640] | 0.0164 | 0.9836 |
| 90 | T0 | incongruent | -2.6966 | 3.9618 | [-10.3550, 5.3839] | 0.2482 | 0.7518 |
| 90 | T90 | congruent | -1.3320 | 4.1353 | [-9.2075, 7.1264] | 0.3678 | 0.6322 |

### Secondary target-specific local net modulation

| Visual | Target | Congruency | ModulationNet | SE | 95% CI | Fraction >0 | Fraction <0 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | T0 | congruent | -11.9255 | 6.6936 | [-25.2111, 1.0226] | 0.0378 | 0.9622 |
| 0 | T90 | incongruent | -14.8633 | 6.4763 | [-28.2005, -2.5950] | 0.0070 | 0.9930 |
| 90 | T0 | incongruent | -1.2936 | 5.4658 | [-11.8267, 9.7531] | 0.4032 | 0.5968 |
| 90 | T90 | congruent | 2.7372 | 5.7938 | [-8.6271, 14.6910] | 0.6842 | 0.3158 |

### Optional broadest-saved-contour sensitivity

| Visual | Target | Congruency | ModulationNet | SE | 95% CI | Fraction >0 | Fraction <0 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | T0 | congruent | -10.8024 | 5.0467 | [-20.7747, -0.7554] | 0.0168 | 0.9832 |
| 0 | T90 | incongruent | -9.6564 | 4.6223 | [-18.6884, -0.7699] | 0.0162 | 0.9838 |
| 90 | T0 | incongruent | -2.6901 | 3.9703 | [-10.3645, 5.4062] | 0.2494 | 0.7506 |
| 90 | T90 | congruent | -1.3099 | 4.1452 | [-9.1975, 7.1754] | 0.3696 | 0.6304 |

### Descriptive unweighted mean of four net modulations

| ROI | Mean | SE | 95% CI | Fraction >0 | Fraction <0 |
| --- | --- | --- | --- | --- | --- |
| SNR | -6.1095 | 2.8072 | [-11.5318, -0.4901] | 0.0156 | 0.9844 |
| LocalContour | -6.3363 | 3.8693 | [-14.0067, 1.0907] | 0.0484 | 0.9516 |
| SensitivityOuterContour1 | -6.1147 | 2.8139 | [-11.5495, -0.4825] | 0.0156 | 0.9844 |

The mean is taken within each jointly sampled replicate; it is an additional descriptive summary, not a replacement for the separate conditions.

### Primary SNR column contrast modulation

| Visual | Target | Population | Modulation | SE | 95% CI | Fraction >0 | Fraction <0 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | T0 | Ort0 | -10.5583 | 4.9308 | [-20.2068, -0.7438] | 0.0168 | 0.9832 |
| 0 | T0 | Ort90 | -11.7278 | 5.4565 | [-22.4887, -0.8616] | 0.0156 | 0.9844 |
| 0 | T90 | Ort0 | -10.0792 | 4.6042 | [-19.0802, -1.1273] | 0.0126 | 0.9874 |
| 0 | T90 | Ort90 | -10.7193 | 5.0284 | [-20.6369, -1.0562] | 0.0144 | 0.9856 |
| 90 | T0 | Ort0 | -2.0361 | 3.9439 | [-9.7159, 5.9627] | 0.2982 | 0.7018 |
| 90 | T0 | Ort90 | -3.4173 | 4.3408 | [-11.8241, 5.3651] | 0.2160 | 0.7840 |
| 90 | T90 | Ort0 | -1.7531 | 4.0666 | [-9.5031, 6.4935] | 0.3330 | 0.6670 |
| 90 | T90 | Ort90 | -0.5034 | 4.6603 | [-9.5064, 9.1020] | 0.4508 | 0.5492 |

### Secondary local column contrast modulation

| Visual | Target | Population | Modulation | SE | 95% CI | Fraction >0 | Fraction <0 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | T0 | Ort0 | -12.9600 | 6.8041 | [-26.6863, 0.2287] | 0.0266 | 0.9734 |
| 0 | T0 | Ort90 | -11.6342 | 6.5056 | [-24.6764, 1.0231] | 0.0364 | 0.9636 |
| 0 | T90 | Ort0 | -16.7300 | 6.6726 | [-30.3940, -4.0792] | 0.0038 | 0.9962 |
| 0 | T90 | Ort90 | -14.6999 | 6.4301 | [-27.8952, -2.6774] | 0.0074 | 0.9926 |
| 90 | T0 | Ort0 | -1.5189 | 5.4697 | [-12.1304, 9.6160] | 0.3910 | 0.6090 |
| 90 | T0 | Ort90 | -1.1869 | 5.5126 | [-11.8009, 10.0756] | 0.4130 | 0.5870 |
| 90 | T90 | Ort0 | 1.1089 | 5.7534 | [-9.9001, 12.9982] | 0.5732 | 0.4268 |
| 90 | T90 | Ort90 | 3.3766 | 6.0036 | [-8.3205, 15.8437] | 0.7146 | 0.2854 |

Target=Ort0/Opponent=Ort90 for T0; Target=Ort90/Opponent=Ort0 for T90. The CSV explicitly retains all five population labels and their uncertainty for every ROI.

### Matched-baseline visual drive (net)

| ROI | Visual | Aperture target | R2 40%-0% | SE | 95% CI | Fraction >0 |
| --- | --- | --- | --- | --- | --- | --- |
| SNR | 0 | T0 | 21.2548 | 3.3517 | [14.5337, 27.7885] | 1.0000 |
| LocalContour | 0 | T0 | 26.0438 | 4.4467 | [17.5932, 35.2389] | 1.0000 |
| SensitivityOuterContour1 | 0 | T0 | 21.3133 | 3.3588 | [14.5752, 27.8664] | 1.0000 |
| LocalContour | 0 | T90 | 26.0850 | 4.3642 | [17.6854, 34.9946] | 1.0000 |
| SNR | 90 | T0 | 21.9815 | 3.4021 | [15.1068, 28.3213] | 1.0000 |
| LocalContour | 90 | T0 | 26.3033 | 4.9703 | [16.0177, 35.7895] | 1.0000 |
| SensitivityOuterContour1 | 90 | T0 | 22.0412 | 3.4100 | [15.1537, 28.3965] | 1.0000 |
| LocalContour | 90 | T90 | 26.5980 | 4.7878 | [16.8180, 35.7507] | 1.0000 |

### Incongruent target/opponent redistribution

| ROI | Visual/target | Target modulation | Opponent modulation | Target-minus-opponent modulation | SE | 95% CI | Fraction >0 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| SNR | 0/T90 | -10.7193 | -10.0792 | -0.6400 | 0.7916 | [-2.2236, 0.8642] | 0.2172 |
| SNR | 90/T0 | -2.0361 | -3.4173 | 1.3811 | 0.7258 | [-0.0667, 2.8007] | 0.9684 |
| LocalContour | 0/T90 | -14.6999 | -16.7300 | 2.0301 | 1.0414 | [-0.0086, 4.0922] | 0.9742 |
| LocalContour | 90/T0 | -1.5189 | -1.1869 | -0.3320 | 0.8738 | [-2.0423, 1.3826] | 0.3586 |

## Scientific answers

1. Primary SNR: yes, negative net modulation in all four point estimates, with strongest
   evidence for visual0. The separate visual90 intervals cross zero. The four-pair mean
   interval excludes zero; this remains conditional on stable cross-run measurement.
2. Broadest-contour sensitivity closely agrees with SNR because it covers 99.64% of SNR.
   Local contours are less uniform: 3/4 point estimates negative, V90/T90 positive;
   the local four-pair mean interval crosses zero. Attenuation is not uniformly established
   for every local aperture/condition.
3. SNR Delta0 and Delta90 contrast modulations are negative in all four pairs.
   Congruent and incongruent conditions remain distinct in tables/figures.
   The baseline visual drive is positive for both orientations, with intervals above zero.
4. Incongruent stimulation does not show a 40%-related increase of absolute matched
   target-column means in either primary or local ROI: both target and opponent modulations
   are negative in these pairs. In SNR V90/T0, opponent reduction is larger than target
   reduction (+1.3811e-3 relative redistribution); in local V0/T90, opponent reduction is
   larger (+2.0301e-3). The other incongruent pair in each ROI gives opposite redistribution
   direction. All four of these incongruent redistribution intervals cross zero.
   A uniform target-activation or opponent-suppression explanation is not established.
   The previous signed weighted projection is not identical to a difference of unweighted
   column-pool means; their aperture/spatial weighting differs.
5. Yes: the previous reviewed signed-selective modulations are positive in4/4 point
   estimates (combined+2.8962e-4), while SNR net modulations are negative in4/4
   (combined-6.1095e-3). Increasing selective bias can coexist with a decreasing net opto
   increment. The local-aperture exceptions and population-attribution uncertainty remain.

Local T0/T90 apertures differ in area/shape; all quantities are means, not summed activity.
Between-target differences cannot be called pure amplitude differences.
The bootstrap covers saved-valid trial sampling conditional on fixed masks and maps,
not cross-run drift, calibration/mask uncertainty, or residual reference/green3 misalignment.
Native maps follow the requested direct same-index subtraction; no new spatial transform.
The result is consistent with empirical net attenuation; it does not identify a
normalization mechanism or authorize model architecture expansion.

## Validation and reproducibility

8/8 new regression tests passed. Runtime read only original January R2/R4 trials,
verified all saved-valid slice/TS-trial lists and exact visual/timing links,
reused canonical masks, rejected empty column supports, and reproduced native map means.
Original per-trial projections were reproduced using their original run-specific weights
only as a provenance check; they did not calibrate the new empirical ROI means.

Saved condition-map maximum error: 0.
Native manual ROI/map-mean maximum error: 1.388e-16.
Original trial-projection maximum error: 9.931e-17.
Original signed bootstrap maximum reproduction error: 2.168e-18.

Seed4172603, generator mt19937ar, 5000 replicates. The deterministic original resampling
plan was reconstructed and reproduced every saved signed draw. Each unique baseline is
sampled once per replicate and reused across both targets and every ROI/population.
The MAT now saves the actual 1-based within-condition positions, slice/TS lists and trial means.
Covariance and target-minus-opponent common-mode cancellation tests passed.
No uncertainty was inferred from signed-projection SEs.
MAT was compressed without recomputation; all90 numeric arrays roundtrip unchanged.
Final redistribution-export helper reproduced its saved CSV byte-for-byte.
Seven SVG/PNG figures rendered and visually inspected.
No MATLAB process, model fitting, old bootstrap/objective surfaces or accepted tests rerun.
No animal files, legacy neurometrics, decoders, model/calibration/bounds or protected tags changed.

## Files / stop point

Repository changes (all new milestone work UNCOMMITTED):
models/unifiedV1/neural/januaryNativeOptoDecomposition.py
models/unifiedV1/neural/tests/testJanuaryNativeOptoDecomposition.py
models/unifiedV1/neural/NATIVE_OPTO_DECOMPOSITION_REVIEW.md
models/unifiedV1/neural/NATIVE_MAP_MASK_AUDIT.md (superseding note)
.codex/HANDOVER.md
No MATLAB file structure change, so no repository-map regeneration.
HEAD remains03a4756091ed497dab8d7cb348a3f5a087baa4bc. No commit or push in this milestone.

Output directory:
C:\Users\pt8363\.codex\visualizations\2026\10\03\01a1039d-e74e-7133-9bfb-73c23559d970\january-native-opto-decomposition

CSV: januaryNativeEffects.csv, januaryNativeContrastModulation.csv,
januaryNativeBaselineVisualDrive.csv, januaryNativeMeanModulation.csv,
januaryNativeTargetMinusOpponentModulation.csv.
MAT: januaryNativeOptoDecomposition.mat (~25.9MB compressed, numeric Level-5).
MAT array orders: Effects/Modulation/VisualDrive=[comparison,ROI,population];
draws add first dimension=replicate. ROI order=[SNR,LocalContour,SensitivityOuterContour1];
population order=[Net,Ort0,Ort90,Target,Opponent]. Links columns=[R4,R2,visual,contrast,target].
ROIMasks=[ROI,target,y,x]; ColumnMasks=[y,x,orientation]; native delta maps=[y,x,point].
1-based ResamplingPositions index the condition's saved valid slice/TS lists; never physical slice IDs directly.
JSON: januaryNativeProvenance.json; review: januaryNativeScientificReview.md;
validation: januaryNativeValidation.txt.
Figures (each .svg and .png):
januaryBaselineVisualDrive
januaryNetMatchedEffects
januaryNetContrastModulation
januaryColumnEffects_SNR
januaryColumnEffects_LocalContour
januaryColumnEffects_SensitivityOuterContour1
januaryTargetOpponentModulation
Contact sheet: januaryNativeReviewContactSheet.png.

No additional MATLAB command is required. Empirical milestone complete; STOP for review.
Do not construct a model analogue, recalibrate, refit N0-N3/upstream parameters,
change behavioral decoders, or expand the architecture.
