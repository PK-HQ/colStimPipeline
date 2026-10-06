# January 31 visual-only calibration transport review

2026-10-05. **C. PROVENANCE INSUFFICIENT.** January 31 R2 signed transport was not evaluated. This is neither a demonstrated calibration success nor a demonstrated calibration failure. The missing link is the independently supported mapping from the orientation-reference grid into R2's acquisition grid. No architecture inference follows from this stop.

## Checkpoint and scope

The scientifically accepted held-out calibration diagnostic (14/14 tests) was checkpointed first:

- Commit `3c44091e402f04f32a1ea3409d7c3fc6aba6e4df`.
- Annotated local tag `unifiedV1Phase-heldout-calibration-transport`.
- No push; unrelated working changes and pending calibration MATLAB files excluded.

This new January 31 audit/review is **uncommitted**. It reads named January 31 products and preserved prior outputs. No native signed projection, new model forward evaluation, calibration fit, bootstrap, encoder/decoder fit, new registration, mask change or architecture extension was performed. Existing accepted numerical outputs remain unchanged.

## Provenance that passes

The actual run is `M28D20240131R2TS.mat` (Monkey28, NumRun2), paired with `M28D20240131R2StabIntgS004E010.mat`. There is no standalone R2 entry in the saved experiment list. Saved entries116/117 (summaryblocks38/39, runsR4/R5) explicitly link `baselineTS='2'`, reference115 (Jan31R0), alignment97 and current/opto `greenImgID=2`. Those opto fields do not identify a separate baseline green.

All110 native 512x512 map slices are finite. The144 original TS trials contain110 saved-valid BLK trials, exactly10 per each of11 conditions. Every identity passes:

`DataTrial(:,:,k) -> iBLKTrial(k) -> original TS trial`

and `iBLKTrial(iValidBLKCond{c}) == iValidBLKTrialCond{c}`. CurrCond is checked. Outcome does not select validity. All underlying IDs are exported. No fixation-marker filtering or count rebalancing occurs.

Saved response frames are **4:10 inclusive**; saved anchor and trial-normalization frames are **1:3**. Acquisition metadata records20Hz, FrameDuration=50.001998901ms,24frames. `gaStabIntegrate.m` integrates `(mean(response frames)-mean(normalization frames))/mean(normalization frames)`. The authoritative frame selection is unchanged: nominal200-500ms relative to fixation/trial start; task visual onset150ms gives the intended+50ms latency. The imaging-trigger/behavioral-clock offset remains unresolved and nonblocking. The legacy-20ms display offset is not applied. DAVersion is4.2.9. Equal native dimensions are a geometry check, not proof of green registration.

Visual-only conditions are c1blank; c2-6V0 and c7-11V90 at **0/8/11/15/40%**, SF2, phase0. Their projector backgrounds are `Dot0125P00000L000HTInf.bmp`, not patterned opto. They differ from Jan26's0/6/9/11/40%; any future admitted forward comparison must evaluate their exact inputs rather than interpolate. The historical calibration's11-condition support remains unchanged.

Jan31R0 orientation source is `run0/M28D20240131R0OrientationP2.mat`. RespCondPCA is512x512x12; labels0:15:165 establish zero=index1, ninety=index7. The unchanged sign is saved response90 minus response0, positive for90. Crop is[1,1,512,512]; pixel size0.01605882mm. Its **88413-pixel** Mask exactly matches canonical `imagingData.mask(:,:,38)` and `(:,:,39)`. Reference weight and mask hashes are recorded. This confirms the saved reference support; it does not establish that R2 shares that physical grid.

## Coordinate link that does not pass

The configured Jan31 reference entry115 uses an empty greenImgID, which `generateFilenames.m` resolves to Jan31 `green_binned.bmp`. The saved opto entries identify Jan31 `green2_binned.bmp`. **Neither R2's TS header/log nor a baseline-specific experiment field identifies its own session green.** The acquisition log spans15:41:03-16:02:14.

The nested acquisition setting `VDaqSettings.refimg.filename` instead names `Y:\Chip\Chip20240126\green_binned.bmp`. This discrepancy was traced, not silently discarded. `VDaq.callbackLoadRefImage` loads a GUI reference image; `callbackUpdateRefImage` writes GUI CData. `saveTrial` bins and saves camera data without applying that reference image as a registration. Therefore it establishes a displayed Jan26 reference, **not** an alternative transform or proof that Jan31 R2 acquired on the Jan26 grid. It cannot authorize reuse of Jan26's orientation weights or transform.

The existing Jan31 `transformParams.mat` contains a typed affine2d TransformationMatrix:

```
1  0  0
0  1  0
0  0  1
```

Its source/target image filenames and baseline-run association are not stored. The producer's direction is reference/moving -> current-session/fixed, using MATLAB row vectors. `generateFilenames.m` supplies one transform file per date rather than a baseline-specific transform. Thus the saved opto green2 configuration does not independently bind that identity matrix to R2. Forward/inverse are identical, so inversion cannot resolve this issue. The matrix was decoded from its actual typed MAT property; inability to read a MATLAB object is not the blocker.

The two Jan31 green files differ: descriptive raw-pixel correlation=0.983150, gradient correlation=0.335438. No pass threshold was selected from these values. Image resemblance, timestamps, equal crops and equal ROI sizes do not supply the missing acquisition link. No registration was estimated and no convention was selected by correlation. `refcfg`, dx/dy and stabilization transforms were not repurposed as green transforms.

The exact missing evidence is an acquisition-era record or independently documented camera/reference continuity that binds Jan31R2 to a particular green grid and establishes the existing reference-to-that-grid mapping (or documented unchanged reference grid). This phase stops here instead of constructing a mapping.

## Fixed-calibration comparison

The original frozen mapping is `P_data=a+b*P_model`, with **a=0.00021244563475114026**, **b=0.028151331512432903**. It is genuinely Jan26R2-only, with no opto neural calibration inputs. The following original/prior metrics are recomputed only from accepted saved rows; no parameters are estimated.

| Dataset / frozen donor | Evaluated N | Pearson | Spearman | RMSE | MAE | Sign agreement | Mean data-minus-prediction residual |
|---|---:|---:|---:|---:|---:|---:|---:|
| Original Jan26R2 / Cluster1 | 11 | 0.964230 | 0.981693 | 0.000271775 | 0.000219470 | 10/11 | approximately0 |
| Same Jan26R2 / Cluster2 donor | 11 | 0.960528 | 0.981693 | 0.001480355 | 0.001113594 | 10/11 | approximately0 |
| Independent Jan31R2 / Cluster2 | **0** | not evaluated | not evaluated | not evaluated | not evaluated | not evaluated | not evaluated |

Original performance is in-sample calibration, not held-out validation. The previous donor comparison uses the same Jan26 data with the saved Cluster2 visual gain. Its RMSE is about5.45times larger despite high correlation. Jan31 has11 available conditions/110 trials but zero admitted transport observations. CSV NaNs explicitly mean **not computed because the provenance gate failed**, not zero response or a numerical failure. Raw predictions, calibrated predictions and conditionwise data-minus-prediction residuals are preserved for the accepted comparisons; all Jan31 numerical fields are unavailable. No Jan31-only affine diagnostic was fitted.

No observed transport failure exists here to attribute to sign reversal,0/90 inversion, crop mismatch or a donor mismatch. Correct labels/crop/reference masks pass their local checks; session-green and transform applicability remain unresolved. No undocumented alternative convention was tried.

## Outputs and validation

All results are under `outputs/unifiedV1Phase/jan31-visual-calibration-transport/`:

- `visualCalibrationTransport.csv`: full requested metrics, fixeda/b and evaluated-status flag.
- `visualCalibrationConditionResiduals.csv`: accepted original/donor predictions/residuals; Jan31 blocked rows with exact condition inputs.
- `jan31Conditions.csv` and `jan31SavedValidTrialIdentity.csv`: all exact conditions and110 saved-valid slice/TS identities.
- `jan31ProvenanceAudit.json`: source SHA256 hashes, frame/geometry/reference/ROI checks, actual affine and preview-reference discrepancy.
- `jan31CoordinateSanityChecks.csv` and `decision.json`: explicit check statuses and C decision.
- `january31VisualCalibrationTransport.svg` / `.png`: accepted original/donor comparison plus visibly blocked Jan31 panel; no fabricated scatter.
- `validation.json`: **13/13 targeted Python tests passed**. Tests include rejected partial coordinate chains, malformed affine matrices, actual saved-trial identity and rejection of mismatched IDs, outcome-independent validity, unchanged coefficients, exact contrasts, blocked numerical fields, tied-rank statistics and display-reference semantics. No new MATLAB code or runtime request; accepted unchanged MATLAB results remain valid. Figure rendered and visually checked.

The robust empirical interpretation remains intact: canonicalR3/Cluster2 primary, R4 low-power sensitivity; effective net opto attenuation; R3 congruent-negative/incongruent-positive signed point estimates; full L-chamber behavior as decoder target. The old R4 universal-positive requirement is not restored. Neither current signed mismatch nor this provenance stop authorizes an encoder extension. **Stop for scientific review.**
