# R3 canonical neural-behavioral bridge review

2026-10-05. **R3 passes the canonical provenance gate. Net attenuation survives; the R4 universal-positive signed-modulation target does not.** Recommendation: **gather one more diagnostic before deciding**, keeping the existing upstream encoder provisionally unchanged. No model/decoder fit or architecture change has been performed. R4 outputs remain separate and intact.

## Physical definitions and inference

Visual drive is the R2 response. Delivered opto drive is the saved, fixed stimulation setting. Effective neural opto response is R3(patterned opto + visual) minus R2(matched visual baseline). This is a matched-baseline effect, not total optogenetically evoked activity. Net modulation is Delta(C40,V,O)-Delta(pooled C0,O). Signed modulation uses the existing continuous orientation projection, aligned to the opto pattern. Iso/ortho refers to the C40 visual orientation; pooled C0 has no visual orientation or congruency. These diagnostics do not alone establish total-response superadditivity or a necessary architecture extension.

All native saved-valid trials are retained: 120 R2 and 198 R3 imaging trials. Pooled C0 counts are 24/20/20 (R2/O0/O90). R2 resampling retains the accepted 5,000 draw indices/seed 4172603; R3 uses independent deterministic seed 4172604. Shared baseline draws and trial-level multivariate observables preserve covariance across endpoints/ROIs. R3 is not paired with R4 opto trials. R3-versus-R4 comparisons share the same R2 draw indices. No previous nominal-label bootstrap outputs are averaged to approximate a pool.

Only 0 and 40% are exactly matched. Intermediate R2 and R3 raw maps and choices are exported separately, without control interpolation. Primary ROI is SNR; target-specific local contours 74/64 are secondary means and contour 1 is sensitivity. Frozen signed projection support/calibration and all masks remain unchanged.

## Primary neural results

R2 SNR visual-only means: C0=0.00346835, V0/C40=0.02323618, V90/C40=0.02693679 dF/F. Visual drive therefore rises by +0.01976782 and +0.02346844 dF/F.

R3 raw pooled-C0 opto means are 0.01565519 (O0) and 0.01808475 (O90). Effective C0 net responses are +0.01218683/+0.01461639 dF/F; opto-aligned signed effects are +0.00105388/+0.00109891. At C40 the four effective net responses are -0.00021310, +0.00509374, +0.00150247, +0.00003082 dF/F in V0/O0, V0/O90, V90/O0, V90/O90 order. Attenuation of an opto effect does not require its C40 level itself to be negative.

| C40 condition | Net modulation dF/F [95% CI] | Opto-aligned signed modulation [95% CI] | Iso modulation | Ortho modulation | Iso - ortho |
| --- | --- | --- | --- | --- | --- |
| V0/O0 | -0.01239993 [-0.02083189, -0.00433884] | -0.00030142 [-0.00076200, +0.00013141] | -0.01214609 | -0.01294115 | +0.00079506 |
| V0/O90 | -0.00952265 [-0.01967540, +0.00054311] | +0.00028678 [-0.00009163, +0.00069138] | -0.00954780 | -0.00981358 | +0.00026578 |
| V90/O0 | -0.01068436 [-0.01808755, -0.00362866] | +0.00002492 [-0.00050363, +0.00057594] | -0.01142044 | -0.01013320 | -0.00128724 |
| V90/O90 | -0.01458557 [-0.02220946, -0.00728993] | -0.00032828 [-0.00096952, +0.00033112] | -0.01627342 | -0.01413240 | -0.00214102 |

Combined mean net modulation is **-0.01179813**, SE 0.00301964, percentile CI **[-0.01768822,-0.00593034]**, fraction of draws >0 = 0/5000. Net point estimates remain negative 4/4, although the V0/O90 individual interval includes zero.

Combined opto-aligned signed modulation is **-0.00007950**, SE 0.00010151, CI **[-0.00027827,+0.00012309]**, fraction >0 = 0.2184. Congruent points are negative and incongruent points positive; every individual signed CI includes zero. There is no resolved universal positive signed contrast modulation in the canonical run.

Both binary iso/ortho modulation components are negative in all four point estimates. Only V90/O90 has a resolved SNR iso-minus-ortho difference: -0.00214102, CI [-0.00407182,-0.00007818]. This differs from the old R4 V90/O0 observation. Local aperture weighting also matters: V0/O0 local iso-minus-ortho is -0.00223697, CI [-0.00442142,-0.00001122], while the SNR point is positive with an unresolved interval. Binary and continuous projection weights are distinct; this does not establish a new mechanism.

## R3 versus retained R4 sensitivity

Pooled-C0 effective effects establish the stronger canonical response directly:

| Pattern | R3 net dF/F | R4 net dF/F | R3 aligned signed | R4 aligned signed |
| --- | --- | --- | --- | --- |
| O0 | +0.01218683 | +0.00072791 | +0.00105388 | +0.00014598 |
| O90 | +0.01461639 | +0.00130518 | +0.00109891 | +0.00013415 |

These are point estimates from shared-baseline runs; contrast modulation is a separate quantity below.

| Condition | R3 net | R4 net | R3 signed | R4 signed |
| --- | --- | --- | --- | --- |
| V0/O0 | -0.01239993 | -0.00594393 | -0.00030142 | +0.00001164 |
| V0/O90 | -0.00952265 | -0.00637453 | +0.00028678 | +0.00036679 |
| V90/O0 | -0.01068436 | -0.00720105 | +0.00002492 | +0.00036563 |
| V90/O90 | -0.01458557 | -0.00458305 | -0.00032828 | +0.00040753 |
| Combined mean | -0.01179813 | -0.00602564 | -0.00007950 | +0.00028790 |

R4 combined net CI is [-0.01147429,-0.00050653]; signed CI is [+0.00006742,+0.00050387]. The shared-baseline R3-minus-R4 combined differences are net -0.00577249, CI [-0.01033049,-0.00119288], and signed -0.00036740, CI [-0.00065396,-0.00007764]. These are same-day run comparisons, not independently randomized power-dose effects; block drift remains possible.

## Measured behavior and power-matched frozen encoder

R3 C0 choice90 is 6/20 for O0 and 14/20 for O90, versus R2 12/24. Each pattern shifts choices toward its own orientation by 20 pp; the within-R3 O90-minus-O0 C0 physical difference is 40 pp, Wilson-difference CI [9.03,61.85]. At C>0 the V0/V90 biasing differences are C8=50/60 pp, C12=10/30, C14=10/30, C40=10/0. C40 choices are near ceiling. The established C0-weighted block average reproduces **30 pp** for R3 and **-5 pp** for R4. These are measured behavior, not decoder-defined targets.

The primary behavioral target is the full usable L Cluster-2 aggregate (17 blocks; mean block biasing 19.09 +/- 8.46 pp). R3 agrees in direction and power stratum; its 30 pp is above the aggregate mean. R4 is a low-power weak sensitivity observation, not the definition of the behavioral phenomenon. See L_CHAMBER_BEHAVIORAL_TARGET_REVIEW.md for full42 versus saved20 selection, contrast curves, masking, O0/O90 asymmetry, and existing fits.

Frozen model comparison uses the six unique physical signed effects (two C0 and four C40), with descriptive RMSE/SSE and no fit or new covariance objective. N0-N3 retain their historical Cluster-1/R4 state identities. The saved historical Cluster-2 donor is evaluated separately: visual gain 0.028491435, gOpto=1.043661625, etaNorm=6.136021843. These are existing saved power parameters, not fourfold power extrapolation or new fitted gains. Existing feature/class/phase coefficients reconstruct normalization with maximum accepted-basis error 2.65e-22.

| Frozen state | R3 RMSE | R4 RMSE | R3 relative RMSE | R4 relative RMSE |
| --- | --- | --- | --- | --- |
| Reference Cluster1 | 0.0009312901131342374 | 0.00028809621456668576 | 0.8905001068022743 | 0.7564677067729496 |
| Opto-gain fit on R4 | 0.0008776964791672001 | 0.0002511134876621878 | 0.8392538451932567 | 0.6593604308105291 |
| Normalization fit on R4 | 0.0009266772890649026 | 0.00028329666796462994 | 0.8860893219475116 | 0.7438653127530633 |
| Joint fit on R4 | 0.0008747127222300144 | 0.0002473519856414153 | 0.8364007752059744 | 0.6494836790040006 |
| Reference Cluster2 | 0.0004783697921307382 | 0.0011910042234787388 | 0.4574174523873653 | 3.127275500814726 |

The same frozen Cluster-2 donor is closer to R3 than R4. Power-matched reference relative RMSE is 0.457 for R3/Cluster2 versus 0.756 for R4/Cluster1; absolute R3 RMSE is larger. This is suggestive, not a validated better fitted model: signed calibration was established for R2/Cluster1 and its Cluster-2 transport remains unvalidated. Model net units have no dF/F calibration and are compared only in sign/relative contrast dependence.

Cluster2 predicts net attenuation 4/4. Signed modulations are -0.00088499, -0.00000154, -0.00000166, -0.00088441: congruent decreases, nearly flat incongruent decreases. R3 congruent points now agree in sign; incongruent positive points remain unresolved. Model amplitudes/residuals still warrant review.

## Which conclusions survive, and six critical answers

1. R3 has stronger effective pooled-C0 opto-aligned effects and clear behavioral steering; its signed contrast modulation is not uniformly stronger/positive.
2. Net contrast attenuation survives in all four points and in the combined interval.
3. Iso/ortho decreases survive; the universal positive continuous signed discrepancy and the special R4 V90/O0 binary differential do not generalize. R3 has a different resolved binary condition.
4. A properly power-matched frozen donor explains R3 relatively better than the old Cluster1/R4 comparison, but neither a new fit nor calibration-validated superiority has been established.
5. Cluster2 aggregate behavior provides a coherent positive steering target matching R3 power, unlike the single weak R4 observation. Neural-to-behavior quantitative coupling is not yet validated.
6. A new upstream mechanism is **not currently established as required**. The earlier empirical demand for net-negative plus signed-positive 4/4 was substantially an artifact of choosing R4 as canonical. This does not prove the encoder captures every neural detail.

The old feasibility certificate and mechanism algebra remain mathematical results for their fixed Cluster1 visual gain and saved bounds. They exclude the old empirical sign target within that configuration. They are not automatically a new R3/Cluster2 feasibility result. No expensive grid, bootstrap objective surface, or model fitting was rerun.

## Recommendation and review stop

**Gather one more diagnostic before deciding:** examine the power-matched frozen Cluster2 neural residuals together with its R2 visual-only predictions and the unchanged signed-calibration uncertainty. This can distinguish observation/gain transport from a required upstream interaction. Do not run that diagnostic until review. Freeze architecture provisionally; do not implement candidates or refit Columnar/FeatureSF/FeatureSFPhase decoders now.

20/20 targeted Python tests passed. Both data-only figures were rendered and visually checked. All new work remains uncommitted. No new MATLAB code was added, no fitting/surface/decoder calculation was launched, and no push occurred.

## Output package

`outputs/unifiedV1Phase/january-r3-canonical/` contains januaryNeuralBehavioralBridge.csv (27 physical rows), januaryBridgeInteraction.csv (12 ROI-condition rows), januaryBridgeVisualDrive.csv, januaryBridgeBehavior.csv, januaryBridgePatternBias.csv, januaryBridgeTrialProvenance.csv, januaryBridgeCombined.json, r3VsR4Modulation.csv, r3FrozenSignedRescore.csv, r3FrozenModelPredictions.csv, and validation/provenance JSONs. r3PooledC0.mat holds trial observables, bootstrap indices/distributions and summaries; native cache MAT files preserve means/projections. januaryR3CanonicalBridge.svg/png is the data-only six-panel figure. R4's `neural-behavioral-bridge/` output directory is preserved.
