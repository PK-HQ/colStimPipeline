# January optogenetic linkage review — 2026-10-03

## Decision

Ready for a first neural-constrained fit: **NO**.
Pattern identity is now resolved for all 20 active R4 conditions. The
model-to-widefield measurement conversion remains unresolved. Do not fit
parameters around this missing conversion.

The user explicitly requested a stop if the measurement operator cannot be
scientifically justified. Consequently no full optogenetic metrics, amplitude
residuals, or mechanism diagnosis are claimed from this pass. This is a
documented stop at phase 4, not completion of phases 5–7.

## Phase 1: preserved validated bridge

Commit: 7395c0a8c345c98fce44f4eb6d387d37381660b6
Annotated tag: unifiedV1Phase-neural-forward-bridge

Nine bridge files only. Scoped review confirms buildPhaseV1Encoder supplies
the same upstream population used by behavior; no independent encoder, neural
fit, or 101-to-512 resampling. Full native maps remain in the saved dataset.
The user-reported eight passing tests apply to unchanged bridge MATLAB files.
Existing 25 observation tests remain accepted. No push. Earlier protected tags
retain their original peeled commits.

## Phase 2: pattern identity established

Evidence chain:
1. Saved R4 TS.Header.Conditions.ProjImg identifies the exact two dated paths.
2. getColumnarBitmapV4.m selects imaging orientation indices using bitmapData.orts.
3. utils/generateBitmap.m extracts the selected orientation responses, enhances
   and thresholds each, then removes overlap while retaining channel order.
4. coregisterBitmap2GreenImgV2.m transforms each channel without exchanging it.
5. convertForProjectorGPT.m takes ort=bitmapData.orts(1,bitmapNo,blockID)
   and writes O%05g using ort*100. The code explicitly exports that channel.
6. statisticsL-final43.mat block36 bitmapData.orts is [0 90].
7. Exact repository ColSeries/20240126 files, Pepper/Meta/ColSeries/20240126
   files, and run4 clones have identical SHA256 for each name.

T0: PK\ColSeries\20240126\O00000HE0016G075S00100C74.bmp
SHA256: 63fa96c4f191171c2533dd5e455dc50ea690753fe808f6d2074d8106320fb7d5

T90: PK\ColSeries\20240126\O09000HE0016G080S00100C64.bmp
SHA256: 3efdb9a3a5f2ef53aaf91d1cd5ded00385199566508edc31c5decc1b60c3d317

These identify intended orientation-column targets, not pure physiological
activation of only one orientation class. No projector raster is interpreted
as a native neural-coordinate mask, and the canonical model pattern is not
claimed to reproduce these experimental bitmaps.

parseJanuaryPatternIdentity.m implements the producer rule only for these
exact audited dated names. Other names remain UNRESOLVED. Gain zero yields
NONE; positive gain alone does not prove emitted light in an arbitrary run.

| R4 condition | Visual orientation | Contrast | Target | Valid trials |
|---:|---:|---:|---|---:|
| 1 | 0 | 0 | NONE | 10 |
| 2 | 0 | 0 | NONE | 10 |
| 3 | 0 | 0 | T0 | 9 |
| 4 | 0 | 0 | T90 | 10 |
| 5 | 0 | 8 | T0 | 10 |
| 6 | 0 | 8 | T90 | 10 |
| 7 | 0 | 12 | T0 | 10 |
| 8 | 0 | 12 | T90 | 10 |
| 9 | 0 | 14 | T0 | 10 |
| 10 | 0 | 14 | T90 | 10 |
| 11 | 0 | 40 | T0 | 10 |
| 12 | 0 | 40 | T90 | 10 |
| 13 | 90 | 0 | T0 | 10 |
| 14 | 90 | 0 | T90 | 10 |
| 15 | 90 | 8 | T0 | 10 |
| 16 | 90 | 8 | T90 | 10 |
| 17 | 90 | 12 | T0 | 10 |
| 18 | 90 | 12 | T90 | 10 |
| 19 | 90 | 14 | T0 | 10 |
| 20 | 90 | 14 | T90 | 10 |
| 21 | 90 | 40 | T0 | 10 |
| 22 | 90 | 40 | T90 | 10 |

The CSV includes the full ProjImg, activity flag and evidence in every row.

## Phase 3: baseline linkage; extraction prepared

Saved metadata explicitly associates R4 session113/block36 with baseline
20240126R2 (datastruct.baselineTS='2'; blockData baseline_date/run).
R2 has eleven native conditions, 132 physical slices and twelve saved-valid
trials in each condition. No trial validity was reconstructed from Outcome.

R2 projector gain is 100 in its visual conditions, but their exact ProjImg is
PK\LumSeries\Dot0125P00000L000HTInf.bmp. The repository LumSeries file has
all-zero raster indices and a black palette entry zero. It is a zero-light
baseline, independently of the filename's apparent meaning.
SHA256: 7ae46199b6c881ab9bc01f852702996839c860db7c842aeb5fe83cc5b09aa9aa

R2 conditions:
- c1 blank (TypeCond=0, orientation0, contrast0).
- c2–6: orientation0, contrasts [0 6 9 11 40].
- c7–11: orientation90, contrasts [0 6 9 11 40].
- All visual conditions have SF2, size2, phase0, position [2.2;-4.05].

Exact matching requires TypeCond, orientation, contrast, size, SF, phase,
incorrect-target contrast, both position coordinates, and all saved visual
duration fields. Projector fields deliberately differ.

| Visual orientation | Contrast | R2 baseline | R4 T0 | R4 T90 |
|---:|---:|---:|---:|---:|
| 0 | 0 | 2 | 3 | 4 |
| 0 | 40 | 6 | 11 | 12 |
| 90 | 0 | 7 | 13 | 14 |
| 90 | 40 | 11 | 21 | 22 |

R4 blanks c1/c2 both match R2 blank c1; they remain separate.
Unmatched R2: c3–5 and c8–10 (contrasts6,9,11).
Unmatched active R4: c5–10 and c15–20 (contrasts8,12,14).
No contrast interpolation, merging or forced match.

extractJanuaryBaseline.m calls the unchanged buildNeuralTrialIndex and
averageNeuralConditions, retaining maps/counts/slice and TS-trial lists.
validateJanuaryOptoLinkage.m will save these products in januaryOptoLinkage.mat.
This extraction completed in MATLAB R2023b Update11; all six new tests passed. Native maps, projections and eight matched differences are saved.
The exported linkage CSVs were regenerated by MATLAB. The completed milestone saved januaryEmpiricalMatchedDifferences.csv and the complete R4 observation alongside the native R2 maps.

The user explicitly confirmed on 2026-10-03: R2 uses green_binned.bmp.
R2 therefore uses the unwarped reference map/mask on the reference grid.
R4 retains its already validated reference-to-green3 transform. Neither run's
native maps are resampled. Each scalar uses its corresponding fixed reference
weights and absolute-weight normalization. The two masks and weight sums remain
saved so the small transform/interpolation/support difference stays inspectable.
Cross-run differences require stable measurement conditions; matching visual
metadata alone does not remove drift. This assumption is labeled in the output.
A sixth test verifies the R2 wrapper preserves maps and projects at the original
reference pixel, with no accidental R4 transform.
## Phase 4: exact measurement definition and missing assumptions

A. Existing V1 population (unchanged):
a=visualGain*contrast/100,
Q=f*poolC*a^2+(1-f)*poolS*a+etaNorm*gOpto*drivePool+G50,
R=(f*complex*a^2+(1-f)*mean(simple,phase)*a+gOpto*drive)/Q.
No-pattern inputs omit both opto terms. f is frozen at 0.70, four simple
phases have equal mass, and the common denominator makes the marginal exact.

B. Current fixed model observable:
P_model = (1/(101*101*4)) * sum_space,SF [R(pref90)-R(pref0)].

It averages the four SF channels [1,2,4,8] uniformly, uses the existing
complex/simple fraction and equal phase masses, and directly contrasts only
the exact preferred0 and preferred90 channels. Other preferred orientations
contribute through normalization, not directly to this signed readout.
It has no behavioral spatial envelope or decoder weights.

Empirical observable:
P_data = sum_native_mask M(x,y)*W(x,y) / sum_native_mask abs(W(x,y)),
where W is the transformed saved response90-response0 reference.
Units are dF/F. This is reference-weighted spatial activity, not a measured
uniform SF/class average or a direct selection of two neural channels.

C. Behavioral decoder:
Columnar/FeatureSF/FeatureSFPhase weights, spatial readout envelope and
decision noise are downstream. None enters P_model. Existing donor parameter
sets stay separately identified; neural evidence does not rank them.

Physical coordinates:
buildPhaseV1Encoder explicitly constructs axisMM=((1:101)-51)*0.08,
so model centers span -4 to +4 mm. Empirical pixels are
0.016058823529411768 mm and the full 512-pixel width is 8.222117647058825 mm.
The model has no saved empirical origin, rotation, retinotopic alignment or
sampling map. Similar field extents do not establish correspondence.
No pixelwise transform or predicted 512x512 map is justified.

Lower-dimensional fallback is retained, with zero fitted measurement
parameters. Its use as an exploratory signed population proxy is transparent.
However, a full optogenetic measurement prediction requires at least the
assumption that reference-weighted fluorescence reflects this uniform
orientation-channel marginal through a fixed positive transfer function
across baseline/T0/T90 and contrasts. The existing code/data do not establish
that assumption. Opto changes spatial recruitment, while the two operators
weight space differently. A visual correlation cannot establish equivalence.

Quantitative amplitude comparison additionally needs a specified conversion
from model activity to dF/F (including baseline/temporal conventions).
Subtracting raw P_model from P_data would mix units. No numerical residual,
data-selected gain, offset, per-condition normalization or fitted observation
weights are introduced to conceal that limitation.

## Phases 5–7: bounded stop and next fit proposal

No full optogenetic forward run, causal-delta metrics or plots were generated
in this pass because the requested measurement stop condition applies.
Existing visual-only Pearson0.93176, Spearman0.93977, sign15/16 remain visual
bridge evidence only. They neither validate opto nor identify its deficiencies.

At present overall drive, etaNorm, relative target potency, spread/recruitment,
measurement weighting and visual encoding cannot be distinguished from these
results. There is no evidence for selecting a primary opto mechanism mismatch.
The known symmetric canonical visual response and asymmetric empirical
magnitudes may reflect several of these sources.

Conditional minimal first fit after the measurement is fixed:
1. One existing effective gOpto for January's cluster1, shared over both targets,
   visual orientations and all conditions. Signed matched opto-minus-baseline
   effects, especially contrast0, constrain upstream perturbation more directly
   than a behavioral decision score. Freeze all other parameters.
2. Consider existing etaNorm only if additional matched contrast dependence
   separates normalization from drive. It is global in the current checkpoint;
   a January-only fit cannot validate global sharing across other clusters.
   Keep fixed for the first fit.
Do not initially fit target-specific potency, spatial spread, fComplex,
visualGain, baseline, decoder weights or noise. Target potency requires
dose/recruitment constraints; spread requires spatial measurement information.
Only two matched contrast levels currently exist, restricting identification.

## Artifacts and validation

Artifacts:
C:/Users/pt8363/.codex/visualizations/2026/10/02/01a0ff05-f273-7de3-8f87-0564f8116101/january-linkage/
- januaryR4PatternLinkage.csv
- januaryR2Conditions.csv
- januaryR2R4ExactMatches.csv
- januaryMatchedVisualGroups.csv

Five new MATLAB files (uncommitted):
parseJanuaryPatternIdentity.m, matchJanuaryVisualConditions.m,
extractJanuaryBaseline.m, validateJanuaryOptoLinkage.m,
tests/testJanuaryOptoLinkage.m.
Six tests cover both targets, off/unknown names, dated-name scope, exact-grid
matching, position/timing mismatches, ambiguous baselines and missing fields.
R2023b mlint is clean. APIs use R2018b-era syntax; this is static review,
not R2018b runtime evidence. New tests/extraction/projections completed in the user interactive session; six of six tests passed. No MATLAB code changed afterward and no rerun is required.
Earlier validated code is unchanged and need not be rerun.




## Completed runtime and empirical output review

User-reported MATLAB R2023b Update11: 6/6 linkage tests PASS; full extraction
and export completed. linkageValidation.txt confirms this result. Inspected
januaryOptoLinkage.mat: R2 native maps 512x512x11 and R4 native maps 512x512x22
are retained. Source code is unchanged since this passing run.

Empirical differences (opto minus exact matched R2 baseline), signed dF/F:

| Visual orientation | Contrast | T0 delta | T90 delta |
|---:|---:|---:|---:|
| 0 | 0 | -0.0000836151 | +0.0001858615 |
| 0 | 40 | -0.0001576260 | +0.0005009343 |
| 90 | 0 | -0.0002014617 | +0.0000824302 |
| 90 | 40 | -0.0005116155 | +0.0005416779 |

All four T0 differences are negative and all four T90 differences positive.
Both target magnitudes are larger at contrast40 than at contrast0 in each
saved orientation group. This is descriptive cross-run evidence, conditional
on stable measurement conditions; no uncertainty/significance calculation or
model fit is implied. At contrast0 the saved orientation labels distinguish
task conditions but do not imply different nonzero visual gratings.
The observed magnitude differences alone do not isolate normalization, drive,
relative potency or spatial recruitment.

Phase3 extraction/projection is now complete. Phase4's calibrated measurement
conversion remains unresolved; phases5–7 full model diagnostics remain stopped.
No additional commit, tag, push or fit was performed during this validation
follow-up. New linkage files remain uncommitted for review. Handover updated.
