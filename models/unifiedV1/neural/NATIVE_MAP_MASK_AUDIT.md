# Superseded audit — SNR primary decision and completed result (2026-10-04)

The user selected the canonical SNR ROI as primary and target-specific historical contours
as secondary. Broad Gaussian semantics were resolved from fit2Dgaussian source:
200 is the generated contour count;index1 is the broadest saved threshold mask, included
only as an optional sensitivity. No primary-footprint clarification is required.
JanuaryR4 contours74/64 confirmed by entry113, saved summaries and acquisition TS bitmaps;
53/63 settings belong to February2 entries120-122 in the inspected script.
The native empirical milestone is now complete and uncommitted for review.
See NATIVE_OPTO_DECOMPOSITION_REVIEW.md for actual numbers and validation.
The original bounded audit below is retained as historical evidence.

---
# January native-map milestone: canonical-mask selection stop

2026-10-04. New milestone is uncommitted; no response decomposition or new bootstrap has run.

## Completed checkpoint
The scientifically reviewed signed orientation-selective contrast-modulation diagnostic,
its tests, review and explicit handover update were committed separately:
03a4756091ed497dab8d7cb348a3f5a087baa4bc
Local annotated tag: unifiedV1Phase-signed-contrast-modulation.
Exactly five files committed. No push. Protected older tags retain their original targets.
The user's explicit request to include the handover superseded its usual local-only policy.

## Required stop
The user instructed: "If the canonical saved masks or their provenance cannot be located
unambiguously, stop and report the candidate files/variables instead of inventing or refitting masks."

The SNR ROI and saved central contour selectors are established, but no separately designated
primary Gaussian-evoked footprint mask/contour selection has been located. It would be an
unsupported choice to declare the largest stored contour the primary footprint or to merge
two target-specific central contours. Do not compute native-map results until this is resolved.

## Exact candidates and numerical mask audit
Canonical full summary:
\\172.17.49.6\data\Chip\Meta\summary\statisticsL-full43.mat

analysisBlockID(36)=113; datastruct(113) is Chip, 20240126, run4.
Reference entry 111 is 20240126R0. Baseline is run2. greenImgID=3.
The Gaussian response source is Chip20240126/run1/Data_vdaqlog.mat, gaussianCond=2.

| Candidate | Saved variable | Pixels | Status |
|---|---|---:|---|
| Full SNR ROI | imagingData.mask(:,:,36) | 107052 | Exactly equal to original R0 OrientationP2 Mask |
| Broadest stored Gaussian contour | imagingData.gaussfit(1,1,36).area | 106666 | Candidate only; no primary-footprint designation found |
| T0 central contour | imagingData.gaussfit(1,74,36).area | 41194 | Selected by bitmapData.gaussianContourLevel(1,1,36)=74 |
| T90 central contour | imagingData.gaussfit(1,64,36).area | 46958 | Selected by bitmapData.gaussianContourLevel(1,2,36)=64 |

Original Gaussian file:
\\172.17.49.6\data\Chip\Chip20240126\gaussianFit.mat
Variables: ROIMaskgaussian (1x200 struct with threshPercentile and area), centerCoords=[281,277].
All 200 saved contours are nested. Summary areas at indices 1,64,74,200 are byte-value
identical to the original Gaussian-file masks. Each tested contour has zero pixels outside SNR.
Contour74 is contained in contour64; contour64 has 5764 pixels outside contour74.
Both central contours are contained in contour1, which is contained in SNR.
These checks are for saved reference-grid masks, NOT a verified selected native R2/R4-frame
hierarchy. Mask-frame use must be recorded when the primary selection is resolved.

Original SNR file:
\\172.17.49.6\data\Chip\Chip20240126\run0\M28D20240126R0OrientationP2.mat
Variable Mask. It exactly matches imagingData.mask(:,:,36).

Canonical existing column definitions:
statisticsL-full43.mat: bitmapData.columnarbitmap(:,:,:,36), bitmapData.orts(1,:,36)=[0,90].
Independent saved pre-overlap product:
\\172.17.49.6\data\Chip\Chip20240126\M28S20240126P2.mat
Variable columnarBitmap(:,:,1:2).
The summary column masks exactly equal the historical fixed overlap subtraction
(columnarBitmap(:,:,1)>columnarBitmap(:,:,2), and converse).
Summary column counts: 3247 T0 pixels, 2701 T90 pixels; zero overlap.
No new threshold, mask or projector mapping was created.
Existing bitmapData.columnarbitmapCoreg(:,:,:,36) contains fractional interpolation values;
the historical demo uses >0.5 for its target construction. Native-frame application remains
to be verified after canonical primary-mask selection; do not silently threshold or warp anew.

Reference-grid column submask counts:
contour1: T0=3232, T90=2701.
contour64: T0=1403, T90=1379.
contour74: T0=1277, T90=1162.
contour200: T0=0, T90=16 (cannot support both populations).

## Why historical naming is insufficient
convertForProjectorGPT2.m selects imagingData.gaussfit at the target-specific central
gaussianContourLevel indices. Its demoProducts.gaussianMaskCamspace is that central contour.
+demoLegacy/plotDemoOptostim2.m calls the larger of these two central masks
mapData.displayedGaussianFootprint; this does not designate an independent broader ROI.
The only saved demo maps found in the canonical Chip/Meta/demo-optostim folder are
demo-optostim_Chip_L_sess89_20230906R2_maps.mat; no January demo maps were found.
September contents were NOT loaded or used.

bitmapData.gaussianContourLevelMax(:,36)=[200,200] is the NUMBER of generated contour levels
passed to fit2Dgaussian, not a selected evoked-footprint mask index.
bitmapData.nColumnsWanted(1,:,36)=[20,20]; saved nColumns(:,36)=[21,20].

## Bootstrap plan / remaining work
bootstrapJanuaryNeuralDeltas.m saves per-trial projections, slice/TS-trial provenance,
seed, generator and draws, but does not save actual resampling indices.
After masks are resolved, reconstruct the validated mt19937ar plan in MATLAB using the
saved seed/count and same sorted unique R2 then R4 condition order. Draw each baseline
condition only once per replicate and reuse across targets and all ROI/column observables.
Verify reconstructed signed draws against the original saved draws before interpreting
new uncertainty. Do not infer native mean uncertainty from signed-projection SEs.

Exact eight links (R4/R2, visual, contrast, target):
3/2,V0,C0,T0; 4/2,V0,C0,T90; 11/6,V0,C40,T0; 12/6,V0,C40,T90;
13/7,V90,C0,T0; 14/7,V90,C0,T90; 21/11,V90,C40,T0; 22/11,V90,C40,T90.

No native-trial response statistics, scientific net-response verdict, new sampling,
decomposition regression tests or figures have been produced: required canonical mask
selection is unresolved. No MATLAB was launched. No N0-N3 refit, calibration, projection,
bounds or model change; no animal writes; no expensive prior computation rerun.

## Required clarification / next step
Identify the exact previously saved file/variable/index for the independently defined
primary Gaussian-evoked footprint. Also specify whether local secondary results should
reuse the existing target-specific central masks 74/64, or identify an already saved
common central contour. Do not infer a new union/intersection or threshold.
Then implement the requested native-map decomposition, paired bootstrap and regression
tests, runtime-validate the bounded new milestone once, report numerical results and stop.

## Session files
Uncommitted repository documentation:
models/unifiedV1/neural/NATIVE_MAP_MASK_AUDIT.md
.codex/HANDOVER.md
No MATLAB structural changes; repository map not regenerated.
Audit artifacts:
C:/Users/pt8363/.codex/visualizations/2026/10/03/01a1039d-e74e-7133-9bfb-73c23559d970/january-native-map-audit
Includes januaryMaskCandidates.json, januaryMaskNestingAudit.json,
januaryNativeMaskAudit.md and read-only inspection helpers.
