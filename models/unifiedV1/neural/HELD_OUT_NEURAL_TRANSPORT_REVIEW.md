# Frozen held-out neural transport scientific review

2026-10-05. The validated R3/full42 correction was checkpointed at **fb1de648cd3fddc3ea89e95beea1b3d7d6edf883**, annotated tag **unifiedV1Phase-r3-canonical-behavioral-target**. Earlier tags are unchanged; no push. This new diagnostic is **UNCOMMITTED**.

The accepted calibration is R2-only and independent of opto neural responses. Its fixed transport to R3 fails quantitatively, even though net attenuation and congruent signed decreases are qualitatively captured. Current evidence does not separate observation/power transport from a reproducible architecture failure across representative Cluster2 data.

## Frozen state and provenance

Primary R3 state is the historical saved Cluster2 Reference upstream case: visualGain0.0284914350460654, gOpto2=1.0436616252684185, etaNorm6.136021842679357. Calibration a=0.00021244563475114026, b=0.028151331512432903 remains unchanged. Historical N0-N3 Cluster1 states retain their protected definitions: Reference, Opto-gain fit, Normalization fit, Joint fit. The Cluster2 Reference donor is an existing power-conditioned case, not a new fitted N0 state or a power scaling heuristic. R4/R11 use the existing Cluster1 Reference, with historical fitted states separately labeled as sensitivities.

Model post-normalization population, all spatial/orientation/SF positions, fixed class fraction/phase mass and signed readout remain unchanged. Saved phase/class coefficients reconstruct existing MATLAB normalization with maximum error2.65e-22. The same frozen R3 predictions reproduce the previous accepted CSV exactly. No decoder enters the observable.

Empirical source: canonical R2/R3 saved-valid native maps, frames4:10/anchor1:3, primary SNR ROI and existing signed projections. Only C0 and C40 have exact matches. One physical C0 pool per target; no nominal-orientation duplicate in the six-effect inference. R3/R4 accepted5000 bootstrap draws are reused. Shared R2 draw indices preserve covariance.

## R3 six physical signed effects

| Physical condition | Empirical [95% CI] | Frozen raw model | Calibrated frozen | Residual data-model | Inside CI |
| --- | --- | --- | --- | --- | --- |
| C0/O0 | +0.00105388 [+0.00086610, +0.00123782] | +0.06119228 | +0.00172264 | -0.00066877 | False |
| C0/O90 | +0.00109891 [+0.00090996, +0.00128042] | +0.06119228 | +0.00172264 | -0.00062374 | False |
| V0/O0 | +0.00075246 [+0.00033090, +0.00113948] | +0.02975551 | +0.00083766 | -0.00008520 | True |
| V0/O90 | +0.00138569 [+0.00105751, +0.00174948] | +0.06113753 | +0.00172110 | -0.00033541 | True |
| V90/O0 | +0.00107880 [+0.00057636, +0.00158259] | +0.06113315 | +0.00172098 | -0.00064218 | False |
| V90/O90 | +0.00077063 [+0.00016058, +0.00139468] | +0.02977610 | +0.00083824 | -0.00006761 | True |

All six effect-level point signs agree. Three calibrated predictions are inside marginal empirical intervals. Both C0 effects are overpredicted; V90/O0 C40 is also outside. Visual-referenced C40 rows are exported separately: congruent rows have the same aligned sign; incongruent rows reverse sign. Physical C0 has no visual axis/congruency, so no visual-referenced C0 row is fabricated.

Residual convention throughout this diagnostic is empirical minus prediction. Raw model units and calibrated signed units are separately exported. CI inclusion is descriptive, not a model-selection test.

## Contrast modulation and component changes

| C40 condition | Aligned signed modulation [95% CI] | Calibrated frozen | Inside CI | Modulation sign agreement |
| --- | --- | --- | --- | --- |
| V0/O0 | -0.00030142 [-0.00076200, +0.00013141] | -0.00088499 | False | True |
| V0/O90 | +0.00028678 [-0.00009163, +0.00069138] | -0.00000154 | True | False |
| V90/O0 | +0.00002492 [-0.00050363, +0.00057594] | -0.00000166 | True | False |
| V90/O90 | -0.00032828 [-0.00096952, +0.00033112] | -0.00088441 | True | True |

Congruent-negative points agree qualitatively. Both incongruent empirical points are positive versus nearly zero negative model predictions; their empirical intervals include zero. Three of four predicted modulations fall inside marginal CIs. All four empirical individual signed intervals cross zero, but the combined predicted mean **-0.00044315** lies below the empirical combined interval **[-0.00027827,+0.00012309]**. Failure of a fixed predicted magnitude can be resolved even when the empirical effect itself is not distinguishable from zero.

Empirical iso/ortho components both decrease in all four point estimates. Model preferred-feature iso/ortho channels also decrease. In congruent cases the model's iso channel falls much more than its opponent; empirically binary column means usually fall together. These are differently weighted observables: the uniform model preferred channels are not a registered measurement of the binary native column ROIs. Their raw values/signs and empirical component CIs are exported, with no single-channel use of signed calibration.

## Net behavior: units kept separate

| Condition | Empirical net modulation dF/F | Empirical modulation/C0 effect | Model modulation/C0 effect | Net sign agreement |
| --- | --- | --- | --- | --- |
| V0/O0 | -0.01239993 | -1.01749 | -1.39080 | True |
| V0/O90 | -0.00952265 | -0.65150 | -0.80959 | True |
| V90/O0 | -0.01068436 | -0.87671 | -0.80949 | True |
| V90/O90 | -0.01458557 | -0.99789 | -1.39018 | True |

Empirical and model net modulation are negative4/4 for R3, and negative12/12 across supported R3/R4/R11 points. Model net is uncalibrated; no raw magnitude comparison to dF/F is made. Fractional change is modulation divided by that same condition's C0 effect, a descriptive point quantity rather than ratio-significance inference. Low-effect denominators, especially R4, can be unstable; additive empirical intervals remain primary. Model congruent net attenuation is stronger than incongruent attenuation; R3 point ordering broadly reflects that contrast pattern.

## Covariance-aware conditional consistency

| Run / saved power case | Six-effect RMSE | Effects inside marginal CI | Modulations inside CI | Max studentized residual / simultaneous95 threshold |
| --- | --- | --- | --- | --- |
| R3 / Cluster2 | +0.00047837 | 3/6 | 3/4 | 7.138 / 2.603 |
| R4 / Cluster1 | +0.00028810 | 5/6 | 4/4 | 1.959 / 2.588 |
| R11 / Cluster1 | +0.00058860 | 1/6 | 1/4 | 4.616 / 2.603 |

The six unique signed-effect empirical bootstrap distributions are centered, studentized by their trial-bootstrap SEs, and their maximum absolute deviation sets a simultaneous95% envelope. This retains endpoint covariance and avoids counting repeated C0 labels as independent data. R3's max residual7.138 exceeds2.603; its centered-bootstrap tail fraction is1/5001. Thus under a fixed calibration/Reference prediction, the data do distinguish a quantitative discrepancy beyond trial sampling. This is a conditional consistency diagnostic, not model selection or a full calibration-uncertainty test.

Saved baseline-only LOCO sensitivity does not bring either R3 C0 prediction inside its empirical interval. However, Cluster2 visual-only transport already fails on the R2 input that produced the calibration: RMSE0.001480355 versus original0.000271775 (LOCO0.000465431). Therefore rejected fixed predictions do not isolate normalization or orientation architecture from observation/gain transport.

## Additional neural runs: R11 supported, other files not silently pooled

All43 saved L blocks are inventoried by existing power band. September neural paths are not inspected. Non-September exact TS/native paths are checked without crawling. Behavioral-only status is never inferred from the behavioral target alone: actual native product existence is recorded.

Only R3/R4/R11 share the already validated 20240126 reference111/green3/alignment97/baselineR2 chain. R11 additionally passes saved mask/coreg columns/Gaussian areas1,64,74, byte-identical bitmaps, exact condition match and saved-valid slice->iBLKTrial->TS identity/window checks. Native shape512x512x220; C0 counts24/20/20, C40 endpoint groups ten each. R11 uses4% duty,0.0360323mW, existing Cluster1; R4 uses2%,0.0180162mW. Delivered settings are fixed across contrast. No continuous power scaling or new gains are introduced.

R11 empirical bootstrap uses underlying saved-valid multivariate trial observables, seed4172605/5000 draws and the accepted R2 positions. Extraction occurs once; its cache, original trial identities and resampling positions are saved. No R3/R4 bootstrap is rerun. This new R11 comparison is explicitly a sensitivity, not a second Cluster2 replicate.

| Run | Net mean modulation dF/F [95% CI] | Aligned signed mean modulation [95% CI] | Calibrated frozen signed |
| --- | --- | --- | --- |
| 3 | -0.01179813 [-0.01768822, -0.00593034] | -0.00007950 [-0.00027827, +0.00012309] | -0.00044315 |
| 4 | -0.00602564 [-0.01147429, -0.00050653] | +0.00028790 [+0.00006742, +0.00050387] | -0.00001761 |
| 11 | -0.00847842 [-0.01378981, -0.00308610] | -0.00009769 [-0.00028208, +0.00009680] | -0.00001761 |

R11 reproduces the congruent-negative/incongruent-positive signed point pattern. Its V90/O0 signed modulation is **+0.00072144**, CI **[+0.00013793,+0.00131923]**, whereas the unchanged Cluster1 model is near-flat negative. Both congruent R11 signed modulations have negative intervals; the model underpredicts their attenuation. One of six effects and one of four modulations fall inside marginal CIs; simultaneous discrepancy persists for all historical Reference/Opto-gain fit/Normalization fit/Joint fit predictions.

This is a real low-power-run mismatch, but R4 and R11 have twofold different delivered power while the frozen model maps both to the same Cluster1 parameters. The evidence therefore does not rule out within-band power representation or ordinary run differences. No dose or block gain is fitted.

Shared-baseline comparisons: R3-minus-R11 combined signed modulation is +0.00001819, CI[-0.00026106,+0.00028688]; R11-minus-R4 is -0.00038559, CI[-0.00067794,-0.00008837]. R3-minus-R4 remains negative with a resolved interval. R3's qualitative pattern is supported by another same-day run; R4's all-positive modulation does not generalize. Run/power covariation prevents treating these as randomized dose contrasts.

Additional Cluster2 neural files exist, including20240118R10,20240131R4/R5 and20240202R4, as well as August products. They have distinct reference/session chains. Their signed-observable spatial provenance has not been validated here, and they are not pooled or scored as equivalent. Only one validated Cluster2 neural block is available in this diagnostic; Cluster2 representativeness is not established by behavioral-only evidence.

## Six explicit answers

1. **Calibration independent of R3 opto? Yes.** R2-only11 conditions; no opto neural contribution. Historical behavioral training is a separate caveat.
2. **Transports adequately without refitting? No under the fixed observation/gain convention.** R3 quantitative failure and independent R2/Cluster2 baseline failure are documented; changing scale was not used as a rescue.
3. **R3 structure distinguishable from frozen prediction? Conditionally yes in magnitude**, using unique-effect simultaneous bootstrap and combined signed modulation. Calibration/cross-power transport uncertainty is not resolved by this conditional result.
4. **Congruent-negative/incongruent-positive pattern agrees? Partly.** Congruent sign agrees; incongruent model is nearly flat negative. R3 incongruent intervals include zero; R11 resolves one positive incongruent effect.
5. **Mismatch survives block variability? A fixed-observer failure occurs in R3 and R11, but systematic Cluster2 failure is unproven.** R4 differs materially, within-band powers differ, and only one Cluster2 coordinate chain is validated. Trial-bootstrap intervals do not quantify population-wide block variability.
6. **Large/systematic enough to reopen architecture? Not established.** Reopening now would conflate observation/visual-gain transport and within-band power representation with the encoder's structural limitations.

## Behavioral constraints and exact next data check

Full42 L targets remain unchanged: band Ns9/17/16, block bias10.56+/-10.32,19.09+/-8.46,28.50+/-9.21pp. Cluster2 is primary; Cluster1/3 generalization and All-L context remain separate. R3's single-block behavior does not define the target. No Columnar/FeatureSF/FeatureSFPhase decoder fit is run.

The one specific check is **independent visual-only calibration transport on20240131R2 for the saved Cluster2 Reference donor, after verifying the existing20240131 reference-to-session projection chain** (reference115, sessiongreen2 for its R4/R5 blocks, alignment97). Exact baseline TS/native maps, transformParams.mat and R0OrientationP2.mat exist. This can test the power-conditioned visual gain/observation transfer on an independent Cluster2-associated session before using its opto responses. Do not estimate scale from R4/R5 opto, invent a mapping, or implement this next check before review. The concrete unresolved issues are cross-power observation calibration and the independent session's unvalidated signed-coordinate provenance.

## Output package, tests and stop

outputs/unifiedV1Phase/held-out-calibration-transport contains calibrationProvenance.json, calibrationInputAudit.csv, baselineFrozenTransport.csv, neuralHeldOutTransport.csv, neuralHeldOutModulation.csv, neuralHeldOutCombined.csv, neuralRunInventory.csv, multiRunModulationDifferences.csv, heldOutConsistency.json, r11Provenance.json and r11TrialObservables.mat. CSVs preserve raw/calibrated predictions, residuals, CI inclusion, sign agreement and feature component distinctions. januaryHeldOutTransport.svg/png is the compact four-panel figure. Reviews are copied alongside results.

14/14 new targeted Python tests pass, including leakage rejection, coefficient/intercept convention, frozen prediction reproduction, shared baseline covariance, actual pooled trial identities, frame/support/bitmap gate and exclusion of unsupported chains. Figure rendered and visually checked. No new MATLAB code; no MATLAB launch, optimization, calibration replacement, decoder change, model change or push. The checkpoint remains unchanged; this milestone is uncommitted.

**Recommendation: NEED ONE SPECIFIC DATA CHECK.**
