# January pooled-zero empirical review

Primary result: SNR net40-minus-pooled-C0 modulation is negative in all4 point
estimates. Its combined unweighted mean remains below zero by the percentile95%
interval. Target-aligned signed orientation-selective modulation is positive
in all4 point estimates and its combined interval remains above zero.
Individual signed intervals all cross zero; V0/T0 is now especially uncertain.

This diagnostic separates mean net activity from the signed orientation-selective
bias component. It does not by itself establish a normalization mechanism,
superadditivity, or justify expanding the model architecture.

## Authoritative window and unchanged analysis

Use the saved gaStabIntegrate definition: frames4:10 inclusive, anchor/normalization
1:3, nominal200-500ms relative to trial/fixation reference at approximately20Hz.
User's task interpretation: visual onset150ms, intended response starts about50ms
after onset. Imaging-trigger versus behavioral-clock offset remains unresolved
and nonblocking. Legacy20ms display offset is not applied to integrated maps.
See JANUARY_RESPONSE_WINDOW_REVIEW.md. No integration/map selection changed.

PrimaryROI=SNR107052pixels. Secondary localROI=contour74(T0),41194pixels,
contour64(T90),46958pixels. Sensitivity=contour1,broadest saved positive-threshold
Gaussian area106666pixels. All are unchanged saved supports; no fitted Gaussian
or model rerun. Local apertures differ by target; all measurements are means,
not summed activity. Between-target differences can include aperture effects.

## Pools, provenance and bootstrap

AtC0 nominal orientation is metadata only: saved Gabor gain0,offset127.
C0 visual orientation/congruency is undefined. KeepT0/T90 separate.
No fixation-marker filtering/stratification, no pre/post analysis, no rebalancing.
Validity is exclusively canonical saved-valid lists, with unchanged
DataTrial(:,:,k)->iBLKTrial(k)->originalTS mapping.

| Physical group | Original conditions | Saved-valid N |
|---|---|---:|
| R2 pooled C0 | 2+7 (12+12) | 24 |
| R4 pooled C0 T0 | 3+13 (9+10) | 19 |
| R4 pooled C0 T90 | 4+14 (10+10) | 20 |
| R2 V0 C40 / V90 C40 | 6 / 11 | 12 / 12 |
| R4 each actual C40 V x T | 11,12,21,22 | 10 each |

Each pooled trial has equal weight; T0's9/10 groups are not averaged as equal
condition means. Fresh5000-replicate unstratified trial bootstrap, deterministic
MT19937 seed4172603. Source-group order is saved in januaryPooledProvenance.json.
Each physical pool draws its originalN trials with replacement. R2C0 is shared
across all4 comparisons; R2C40 is shared across targets within each visual
orientation; R4C0 is shared across both orientations within a target.
The same trial indices drive all ROI, column and signed measurements. There is
no artificial trial pairing across runs. The mean is calculated within each
joint bootstrap replicate, retaining source covariance. Pooled inference never
averages the old nominal-condition bootstrap outputs.

Fractions above/below zero are descriptive bootstrap frequencies, not posterior
probabilities or calibratedp-values. Intervals are percentile2.5/97.5 with linear
quantile interpolation; SE is sample standard deviation (ddof1).

## Pooled C0 effects

All values in the next native tables are dF/F x10^3. Exact unscaled values,
SEs, intervals and fractions are in the CSVs/MAT. Delta0=meanR4pool-meanR2pool.

| ROI | Target | Net | Ort0 | Ort90 | Target | Opponent |
| --- | --- | --- | --- | --- | --- | --- |
| SNR | T0 | 0.727914 | 0.791292 | 0.651047 | 0.791292 | 0.651047 |
| SNR | T90 | 1.305185 | 1.061885 | 2.063134 | 2.063134 | 1.061885 |
| LocalContour | T0 | -0.046440 | 0.840809 | -0.706910 | 0.840809 | -0.706910 |
| LocalContour | T90 | 1.377622 | 1.042722 | 2.713595 | 2.713595 | 1.042722 |
| SensitivityOuterContour1 | T0 | 0.727710 | 0.791292 | 0.651047 | 0.791292 | 0.651047 |
| SensitivityOuterContour1 | T90 | 1.308082 | 1.061885 | 2.063134 | 2.063134 | 1.061885 |

Both primary pooled netC0 intervals cross zero: T0[-3.686966, 5.283006]; T90[-3.182655, 5.794676].

## Actual C40 matched effects

| ROI | Visual | Target | Net | Ort0 | Ort90 | Target | Opponent |
| --- | --- | --- | --- | --- | --- | --- | --- |
| SNR | 0 | T0 | -5.216016 | -4.944023 | -5.670375 | -4.944023 | -5.670375 |
| SNR | 0 | T90 | -5.069343 | -5.821228 | -4.634876 | -4.634876 | -5.821228 |
| SNR | 90 | T0 | -6.473139 | -5.738751 | -7.815266 | -5.738751 | -7.815266 |
| SNR | 90 | T90 | -3.277866 | -3.887308 | -2.461541 | -2.461541 | -3.887308 |
| LocalContour | 0 | T0 | -4.950991 | -5.170997 | -5.125891 | -5.170997 | -5.125891 |
| LocalContour | 0 | T90 | -6.870035 | -9.080429 | -5.067019 | -5.067019 | -9.080429 |
| LocalContour | 90 | T0 | -7.957115 | -7.229964 | -8.707769 | -7.229964 | -8.707769 |
| LocalContour | 90 | T90 | -2.500887 | -4.455205 | -0.829165 | -0.829165 | -4.455205 |
| SensitivityOuterContour1 | 0 | T0 | -5.223219 | -4.944023 | -5.670375 | -4.944023 | -5.670375 |
| SensitivityOuterContour1 | 0 | T90 | -5.081515 | -5.821228 | -4.634876 | -4.634876 | -5.821228 |
| SensitivityOuterContour1 | 90 | T0 | -6.478033 | -5.738751 | -7.815266 | -5.738751 | -7.815266 |
| SensitivityOuterContour1 | 90 | T90 | -3.268624 | -3.887308 | -2.461541 | -2.461541 | -3.887308 |

## C40 minus target-specific pooled C0 modulation

| ROI | Visual | Target | Net | Ort0 | Ort90 | Target | Opponent |
| --- | --- | --- | --- | --- | --- | --- | --- |
| SNR | 0 | T0 | -5.943930 | -5.735315 | -6.321422 | -5.735315 | -6.321422 |
| SNR | 0 | T90 | -6.374527 | -6.883113 | -6.698010 | -6.698010 | -6.883113 |
| SNR | 90 | T0 | -7.201052 | -6.530043 | -8.466314 | -6.530043 | -8.466314 |
| SNR | 90 | T90 | -4.583051 | -4.949193 | -4.524675 | -4.524675 | -4.949193 |
| LocalContour | 0 | T0 | -4.904551 | -6.011806 | -4.418981 | -6.011806 | -4.418981 |
| LocalContour | 0 | T90 | -8.247657 | -10.123151 | -7.780614 | -7.780614 | -10.123151 |
| LocalContour | 90 | T0 | -7.910675 | -8.070772 | -8.000859 | -8.070772 | -8.000859 |
| LocalContour | 90 | T90 | -3.878508 | -5.497927 | -3.542760 | -3.542760 | -5.497927 |
| SensitivityOuterContour1 | 0 | T0 | -5.950930 | -5.735315 | -6.321422 | -5.735315 | -6.321422 |
| SensitivityOuterContour1 | 0 | T90 | -6.389597 | -6.883113 | -6.698010 | -6.698010 | -6.883113 |
| SensitivityOuterContour1 | 90 | T0 | -7.205744 | -6.530043 | -8.466314 | -6.530043 | -8.466314 |
| SensitivityOuterContour1 | 90 | T90 | -4.576706 | -4.949193 | -4.524675 | -4.524675 | -4.949193 |

SNR both0/90-column, target and opponent modulations are negative in all4 pairs. Local net, target and opponent point modulations are also negative4/4; the previous localV90/T90 positive net point estimate becomes negative after pooling.

## Net modulation uncertainty

| ROI | Visual | Target | Estimate | SE | 95% CI | Fraction <0 |
| --- | --- | --- | --- | --- | --- | --- |
| SNR | 0 | T0 | -5.943930 | 4.641005 | [-15.100919, 3.098356] | 0.8988 |
| SNR | 0 | T90 | -6.374527 | 4.056056 | [-14.232274, 1.631522] | 0.9408 |
| SNR | 90 | T0 | -7.201052 | 3.093906 | [-13.200655, -1.079252] | 0.9894 |
| SNR | 90 | T90 | -4.583051 | 3.466860 | [-11.450896, 2.133565] | 0.9052 |
| LocalContour | 0 | T0 | -4.904551 | 6.255759 | [-17.173457, 7.260395] | 0.788 |
| LocalContour | 0 | T90 | -8.247657 | 5.485418 | [-19.110620, 2.163124] | 0.939 |
| LocalContour | 90 | T0 | -7.910675 | 4.107866 | [-16.070683, 0.221809] | 0.9716 |
| LocalContour | 90 | T90 | -3.878508 | 5.057116 | [-13.820312, 5.902829] | 0.776 |
| SensitivityOuterContour1 | 0 | T0 | -5.950930 | 4.652232 | [-15.126651, 3.110960] | 0.8986 |
| SensitivityOuterContour1 | 0 | T90 | -6.389597 | 4.064624 | [-14.266143, 1.624499] | 0.941 |
| SensitivityOuterContour1 | 90 | T0 | -7.205744 | 3.100232 | [-13.216941, -1.077049] | 0.9894 |
| SensitivityOuterContour1 | 90 | T90 | -4.576706 | 3.476504 | [-11.463051, 2.166932] | 0.9048 |

Only SNRV90/T0 has an individual net95% interval wholly below zero. The primary combined inference remains negative; do not claim every individual effect is resolved.

## Combined unweighted mean of four modulations

| ROI | Population | Estimate | SE | 95% CI | Fraction <0 |
| --- | --- | --- | --- | --- | --- |
| SNR | Net | -6.025640 | 2.801978 | [-11.474287, -0.506535] | 0.9836 |
| SNR | Ort0 | -6.024416 | 2.780545 | [-11.488773, -0.595560] | 0.9844 |
| SNR | Ort90 | -6.502605 | 3.080335 | [-12.474908, -0.481536] | 0.9822 |
| SNR | Target | -5.872010 | 2.933254 | [-11.583382, -0.139303] | 0.9784 |
| SNR | Opponent | -6.655010 | 2.920574 | [-12.314939, -0.959542] | 0.9868 |
| LocalContour | Net | -6.235348 | 3.886125 | [-13.866043, 1.183101] | 0.948 |
| LocalContour | Ort0 | -7.425914 | 3.955010 | [-15.145656, 0.132083] | 0.9734 |
| LocalContour | Ort90 | -5.935804 | 3.901208 | [-13.553874, 1.629245] | 0.9368 |
| LocalContour | Target | -6.351488 | 3.928136 | [-14.100845, 1.152229] | 0.9502 |
| LocalContour | Opponent | -7.010230 | 3.911667 | [-14.591046, 0.466172] | 0.9658 |
| SensitivityOuterContour1 | Net | -6.030744 | 2.808563 | [-11.489453, -0.497392] | 0.9836 |
| SensitivityOuterContour1 | Ort0 | -6.024416 | 2.780545 | [-11.488773, -0.595560] | 0.9844 |
| SensitivityOuterContour1 | Ort90 | -6.502605 | 3.080335 | [-12.474908, -0.481536] | 0.9822 |
| SensitivityOuterContour1 | Target | -5.872010 | 2.933254 | [-11.583382, -0.139303] | 0.9784 |
| SensitivityOuterContour1 | Opponent | -6.655010 | 2.920574 | [-12.314939, -0.959542] | 0.9868 |

Local net combined interval crosses zero. Contour1 sensitivity agrees closely with SNR.

## Existing signed orientation-selective projection

Here units are projection x10^4, not native pool mean dF/F x10^3. Raw T0 effects/modulation remain negative; target alignment multipliesT0 by-1 andT90 by+1. Native Net/column means are never sign-flipped.

| Visual | Target | Raw modulation | Target-aligned | SE | 95% CI | Fraction >0 |
| --- | --- | --- | --- | --- | --- | --- |
| 0 | T0 | -0.116417 | 0.116417 | 2.461800 | [-4.797696, 4.846875] | 0.522 |
| 0 | T90 | 3.667884 | 3.667884 | 2.437849 | [-0.990703, 8.429942] | 0.9364 |
| 90 | T0 | -3.656313 | 3.656313 | 2.108424 | [-0.317471, 8.061748] | 0.9642 |
| 90 | T90 | 4.075321 | 4.075321 | 3.985885 | [-3.816604, 11.916617] | 0.8422 |

Target-aligned combined mean=2.878984, SE=1.135472,95%CI[0.674247, 5.038687], fraction>0=0.9952. All4 point estimates positive; all4 marginal intervals cross0. V0/T0 fraction>0=0.522, so its positive point is weak evidence individually. Call this contrast modulation of the signed orientation-selective opto effect, not total opto/neural amplification or evidence of superadditivity.

## Target/opponent interpretation after pooling

Absolute interpretation is retained: both SNR target and opponent column increments become smaller atC40 in all4 point estimates. Combined target modulation=-5.872010 and opponent=-6.655010 (native x10^3), with both combined intervals below0. This does not support a uniform target-activation/opponent-suppression account.

| ROI | Visual | Target | Target minus opponent modulation | 95% CI | Fraction >0 |
| --- | --- | --- | --- | --- | --- |
| SNR | 0 | T0 | 0.586107 | [-0.798030, 1.885886] | 0.8048 |
| SNR | 0 | T90 | 0.185103 | [-1.253627, 1.564052] | 0.6096 |
| SNR | 90 | T0 | 1.936271 | [0.768010, 3.127514] | 0.9992 |
| SNR | 90 | T90 | 0.424518 | [-1.809432, 2.555681] | 0.6468 |
| LocalContour | 0 | T0 | -1.592825 | [-3.967585, 0.706359] | 0.0906 |
| LocalContour | 0 | T90 | 2.342537 | [0.245079, 4.476041] | 0.9868 |
| LocalContour | 90 | T0 | -0.069913 | [-1.537284, 1.462318] | 0.4708 |
| LocalContour | 90 | T90 | 1.955167 | [-0.103873, 3.943113] | 0.9696 |

Relative redistribution DOES change with proper pooling. SNRV90/T0 now has
a positive target-minus-opponent interval: the opponent increment falls more
than the target increment; BOTH absolute increments fall. Its prior nominal-C0
interval crossed0. SNRV0/T90 relative point switches from negative to positive
but still crosses0. LocalV0/T90 now has a positive relative interval, while
localV90/T0 remains unresolved. The prior localV90/T90 positive relative interval
now crosses0. These contrasts depend on condition/aperture; no universal
redistribution direction or architecture conclusion is established.

## Original nominal C0 negative control

Native SNR net means and V90-minus-V0 differences, unitsdF/Fx10^3. Controls retain the previously validated per-condition resampling positions; those old positions are used ONLY for this historical negative control.

| Source | V0N | V90N | V0 mean | V90 mean | Difference | 95% CI |
| --- | --- | --- | --- | --- | --- | --- |
| R2 baseline | 12 | 12 | 1.981409 | 4.955300 | 2.973891 | [-2.900650, 9.493758] |
| R4 T0 | 9 | 10 | 7.549099 | 1.178720 | -6.370378 | [-12.318702, -0.880030] |
| R4 T90 | 10 | 10 | 6.537662 | 3.009416 | -3.528245 | [-10.042894, 2.641889] |

The original separate-label causal C0 V90-minus-V0 net discrepancies were
-9.344269 (T0) and-6.502136 (T90), native x10^3. After pooling, both visual
comparisons use the exact same C0 reference per target, so that nominal-label
C0 discrepancy is0 by definition for point estimates and every joint replicate.
This removes the artificial orientation-specific C0 references; it does not
erase underlying trial variability or identify its mechanism. The negative-control
CSV retains all native populations/ROIs and the original signed projection.

## Runtime/numerical validation

9/9 new scientific regressions PASS: unequal-N trial weighting, target separation,
shared-source covariance, changing nominal-label composition under true pooled
resampling, raw/target-aligned sign definitions, manual map pooling, deterministic
indices, undefinedC0 congruency and MATLAB N-D export.

Real January saved-valid runtime PASS. Fresh per-trial native means reproduce the
validated cache. Independent pooled maps built from concatenated original native
slices reproduce everyROI/column modulation with maximum absolute error
1.6566609195578508e-16. Source hashes match accepted provenance and stay unchanged.
All exported numeric MAT arrays roundtrip unchanged; native modulation CSV stats
reproduce stored joint MAT draws within1.22e-17. Both scientific SVG/PNG figures inspected.
No MATLAB launch, source-data writing, fitting/bootstrap-objective/surface rerun,
calibration/projection/decoder change or model architecture change.

Bootstrap limitations remain those of the accepted analysis: conditional on fixed
native maps/masks, with cross-run drift, mask/calibration uncertainty and small
reference-green/green3 coordinate differences not estimated. No new warp/filter
was introduced.

## Artifacts and files

Output directory:
C:\Users\pt8363\.codex\visualizations\2026\10\03\01a1039d-e74e-7133-9bfb-73c23559d970\january-pooled-c0
- januaryPooledSummary.mat: small numeric point/SE/CI/fraction tables, seed and counts.
- januaryPooledC0.mat: pooledC0/C40 effects, joint draws, native maps, supports,
  summaries, seed, exact trial identities and resampling positions.
- januaryPooledC0Effects.csv
- januaryPooledC40Effects.csv
- januaryPooledContrastModulation.csv
- januaryPooledCombinedModulation.csv
- januaryPooledBaselineVisualDrive.csv
- januaryPooledSignedPooledC0Effect.csv
- januaryPooledSignedC40Effect.csv
- januaryPooledSignedContrastModulation.csv
- januaryPooledTargetAlignedSignedContrastModulation.csv
- januaryPooledTargetMinusOpponentModulation.csv
- januaryC0NominalLabelNegativeControl.csv
- januaryPooledTrialObservableColumns.csv
- januaryPooledProvenance.json / januaryPooledBrief.json / validationReport.json
- januaryPooledNetAndSignedModulation.svg / .png
- januaryPooledTargetOpponentModulation.svg / .png
- POOLED_C0_REVIEW.md / reviewJanuaryPooledC0.py

MAT axis order: nativeC0[2targets,3ROIs,5populations]; C40/modulation
[4pairs,3ROIs,5populations]; draws prepend replicate axis.
Pairs=[V0T0,V0T90,V90T0,V90T90]. ROI/population order is in JSON.
TrialIdentity columns=[originalCondition,DataTrialSlice,OriginalTSTrial], all1-based.
TrialObservables columns are explicitly mapped in the columnsCSV.
ResamplingPositions are1-based indices into that exact physical-pool trial order.

Uncommitted repository files for this correction:
models/unifiedV1/neural/januaryPooledC0.py
models/unifiedV1/neural/tests/testJanuaryPooledC0.py
models/unifiedV1/neural/POOLED_C0_REVIEW.md
models/unifiedV1/neural/JANUARY_RESPONSE_WINDOW_REVIEW.md
models/unifiedV1/neural/JANUARY_C0_PHYSICAL_AUDIT.md (superseding status)
models/unifiedV1/neural/NATIVE_OPTO_DECOMPOSITION_REVIEW.md (superseding status)
.codex/HANDOVER.md

utils/getUsableTrials.m and legacy neurometrics untouched. UnequalNs retained.
No commit or push. STOP after empirical numerical/runtime review.
