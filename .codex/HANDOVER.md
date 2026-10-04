# Current handover — 2026-10-04 reviewed signed diagnostic checkpoint

The user scientifically reviewed and accepted the signed contrast-modulation diagnostic.
Checkpoint this accepted diagnostic separately with its tests, review and this handover;
the user's explicit request to include the handover overrides its usual local-only policy.
Local tag: unifiedV1Phase-signed-contrast-modulation. Do not push.

## Next task
Begin the empirical January native unfiltered matched-baseline map decomposition.
First locate the canonical independently saved Gaussian-evoked footprint, full SNR ROI,
central optostim contour/mask, and 0/90 column definitions. Verify provenance and nesting:
optostim contour subset Gaussian footprint subset SNR ROI.
If masks/provenance are ambiguous, STOP and report candidate files/variables.
Do not invent/refit masks or derive them from projector BMPs.
Use exact validated eight R4/R2 condition links, original saved-valid trials,
and deterministically reconstruct the existing mt19937ar sampling plan if no indices saved.
No N0-N3 refits, calibration/model/parameter/architecture changes, or September data.

The new milestone stays uncommitted for scientific review. Preserve unrelated changes
and animal data. Accepted diagnostic implementation/tests were not rerun.
Prior validated numerical results and source/output paths are recorded below.

---
# Current handover — 2026-10-03 diagnostic complete; scientific review stop

## Next task
Await scientific review. Do not start common-mode/total-response analysis or architecture
expansion. Do not rerun bootstrap, fits, surfaces or accepted tests.
Read models/unifiedV1/neural/CONTRAST_MODULATION_REVIEW.md for complete results.

## IMPLEMENTED / VALIDATED
Scoped prior milestone checkpoint completed:
branch codex/unified-v1-phase; HEAD 027f52e7400d5996faa9209965e8929aed9cf2c1;
annotated local tag unifiedV1Phase-neural-constrained-fit. No push.
Only prior neural-fit milestone files committed; unrelated changes excluded.
Protected pre-neural and neural-extractor tags unchanged.

N0 g=0.0592623 eta=6.13602 Q=14.2724.
N1 g=0.0877547 eta frozen Q=11.4028.
N2 gain frozen eta=0 Q=13.8566.
N3 g=0.0852156 eta=0 lower bound Q=11.2200.
Nearly all improvement is gain; freeing eta adds only delta-Q~0.183.
Eta weakly/unidentified over [0,10]; boundary is not evidence true normalization is zero.
N3 preserves all 8 signs but misses empirical selective contrast-modulation point pattern.

Completed signed contrast diagnostic from existing 5000 paired bootstrap rows.
Empirical pair point estimates positive 4/4; N3 negative 4/4.
Individual CIs cross zero. Combined simple mean=2.8962e-4 dF/F,
SE=1.1172e-4, percentile95=[0.6928e-4,5.0429e-4], fraction>0=.9962.
N3 combined=-0.1523e-4. Original covariance/provenance preserved.
Five new Python diagnostic tests and saved-data runtime passed. Figure inspected.
Source hashes unchanged. No bootstrap/fitting/surface or MATLAB reruns.

## Scientific clarification / UNRESOLVED
Deltas are matched-baseline signed orientation-projection effects:
R(patterned opto + visual) - R(matched baseline + visual), at matched orientation/contrast.
Use "contrast modulation of the signed orientation-selective opto effect".
Not total opto/neural amplification or evidence of superadditivity.
This diagnostic alone cannot justify architecture expansion.
Separate matched-baseline common-mode / total-response analysis is required before claims
about optogenetic subadditivity or normalization. Not started; await review.

## Files changed after checkpoint (uncommitted)
models/unifiedV1/neural/januaryContrastModulation.py
models/unifiedV1/neural/tests/testJanuaryContrastModulation.py
models/unifiedV1/neural/CONTRAST_MODULATION_REVIEW.md
models/unifiedV1/neural/NEURAL_FIT_REVIEW.md
.codex/HANDOVER.md (ignored local memory)
No MATLAB file structure changes; repo map not regenerated.
Artifacts including CSV, MAT, JSON, SVG, PNG, review and validation record:
C:/Users/pt8363/.codex/visualizations/2026/10/03/01a1039d-e74e-7133-9bfb-73c23559d970/january-contrast-modulation

## Takeover prompt
Read AGENTS.md and this handover. Diagnostic is complete and awaiting scientific review.
Preserve results and the signed orientation-selective interpretation; do not start a new
analysis or rerun expensive calculations. Prior handovers below are historical.

---
# Current handover — 2026-10-03 accepted neural-fit checkpoint

The user scientifically reviewed and runtime validated the numerical fit
(4/4 tests) and graphics (4/4 tests). All five figures were inspected.
Authorized now: checkpoint only the neural-fit milestone locally, then add
target-aligned additive contrast modulation from the EXISTING bootstrap draws.
Do not rerun bootstrap/fitting/surfaces; no new model parameters or architecture.

## Validated results and interpretation
N0 gOpto1=0.0592623, etaNorm=6.13602, Q=14.2724.
N1 gOpto1=0.0877547, eta frozen, Q=11.4028.
N2 gain frozen at N0, etaNorm=0, Q=13.8566.
N3 gOpto1=0.0852156, etaNorm=0 lower boundary, Q=11.2200.
Nearly all improvement is gain; freeing eta adds only delta-Q~0.183 beyond N1.
etaNorm is weakly/unidentified across [0,10]; zero-boundary optimum is NOT
evidence that true normalization is zero. N3 matches all eight point signs
but misses empirical contrast amplification. Ratios are unstable when their
denominator effect crosses zero; no ratio-significance claim.

## Checkpoint scope
Ten new neural-fit/graphics MATLAB files + NEURAL_FIT_REVIEW.md + unchanged
describeJanuaryPairs.m dependency. Earlier calibration files, unrelated changes
and ignored local memory/map are excluded. Planned local annotated checkpoint:
unifiedV1Phase-neural-constrained-fit. No push. Protected older tags unchanged.

## Next task
After the scoped checkpoint, compute four signed contrasts and their simple
mean from the same saved bootstrap rows. Report point values, bootstrap SE,
percentile95 CI, fraction >0, N0-N3 predictions, and one compact figure.
Runtime-test only that new diagnostic. Stop for scientific review.
Existing results:
C:/Users/pt8363/.codex/visualizations/2026/10/03/01a1039d-e74e-7133-9bfb-73c23559d970/january-neural-fit

---

# Current handover — 2026-10-03 plot-only recovery

## Next task
In the user's SAME running R2023b session, run only the graphics recovery:

    regenerateJanuaryNeuralFigures('C:/Users/pt8363/.codex/visualizations/2026/10/03/01a1039d-e74e-7133-9bfb-73c23559d970/january-neural-fit');

It runs four NEW graphics-only tests and renders five PNGs from the existing
januaryNeuralFit.mat. DO NOT rerun bootstrap/objective surface/fitting or
the accepted four numerical tests. Review the figures and existing saved
numerical outputs afterward; no scientific decision made in this repair.

## VALIDATED numerical work
The user ran the single R2023b milestone. neuralFitValidation.txt records
4/4 numerical tests passed. Bootstrap, nested fits, surface and profiles
completed. januaryNeuralFit.mat (789732 bytes) and all numeric CSVs were
saved BEFORE plotting; full scientific values are available for reuse.
N3 etaNorm=0 is a valid lower-bound optimum.
Post-plot result.Figures save and final text report were not reached.
No numerical rerun needed; no saved numerical MAT/CSV was rewritten.

## IMPLEMENTED graphics repair / exact cause
Original line84 received too many limits: diff(x) is a vector and
max(diff(x)/12,.03) stays a vector (elementwise maximum); dx/dy were not scalars.
N3 boundary location does not cause this cardinality error.
Scatter x/y limits also collapsed for constant values (zero padding).
A new graphics-only helper derives scalar domain spans, clips centers,
expands constant display ranges and falls back to full domain for a rounded
zero-width window. All explicit xlim/ylim calls audited.

Files changed this repair:
- models/unifiedV1/neural/plotJanuaryNeuralFit.m
- models/unifiedV1/neural/januaryNeuralPlotLimits.m (new)
- models/unifiedV1/neural/regenerateJanuaryNeuralFigures.m (new)
- models/unifiedV1/neural/tests/testJanuaryNeuralPlots.m (new)
- models/unifiedV1/neural/NEURAL_FIT_REVIEW.md (recovery evidence/command)
- docs/REPO_MAP.md (three structural MATLAB additions)
- .codex/HANDOVER.md (this local memory)

R2023b mlint clean. New four-test GRAPHICS runtime pending; tests include
complete five-figure generation with exact/near boundary N3 records,
row/column grids, and collapsed observation ranges.
No existing fitting, bootstrap, evaluator, objective, calibration or bounds
changed. Four numerical-source hashes verified unchanged.

Numeric artifact SHA256 preserved:
Fit MAT: A6F32180FFDCB4EE753EBE9A2796D81CB11F88991D9433A1254CAFDB62EAED6F
Bootstrap MAT: 87D5F230B5911B473AB691C953767FF5E9EF9FC43A8C5121600AD1ABC453004C

## Repository state
Same branch codex/unified-v1-phase; no commit/push. Preserve unrelated changes,
all protected tags and already validated numerical work. Read the recovery
section of NEURAL_FIT_REVIEW.md for the axis audit and saved-result evidence.

---

# Current handover — 2026-10-03 first neural-constrained fit implementation

## Repository state
Branch codex/unified-v1-phase; HEAD 0dc8593fd3ed277de5dbd4527135afbf6cdb770b.
No commit/push. Prior unrelated working-tree changes and protected tags preserved.
The current user's pasted request explicitly authorizes N0-N3 neural fits;
earlier "no fitting authorized" notes below are superseded for this milestone.

## Next task
Run ONE accumulated new-code command in the user's existing MATLAB R2023b
session, then inspect all saved tables/MAT and five figures. Do not rerun
accepted observation/forward/linkage/calibration suites or launch standalone
MATLAB. No new fit results or scientific outcome have been claimed yet.

    addpath('Y:/users/PK/colStimPipeline/models/unifiedV1/neural');
    result = validateJanuaryNeuralFit('C:/Users/pt8363/.codex/visualizations/2026/10/03/01a1039d-e74e-7133-9bfb-73c23559d970/january-neural-fit');

Read models/unifiedV1/neural/NEURAL_FIT_REVIEW.md for exact definitions,
bounds, weighting criteria, input evidence and output contract.

## IMPLEMENTED / files added this session
Seven new MATLAB files under models/unifiedV1/neural:
- bootstrapJanuaryNeuralDeltas.m
- makeJanuaryNeuralEvaluator.m
- fitJanuaryNestedModels.m
- runJanuaryNeuralFit.m
- plotJanuaryNeuralFit.m
- validateJanuaryNeuralFit.m
- tests/testJanuaryNeuralFit.m
New NEURAL_FIT_REVIEW.md. Updated docs/REPO_MAP.md after structural additions.
Local .codex/HANDOVER.md updated, intentionally ignored.
No existing executable code changed.

5000 condition-trial bootstrap replicates, local mt19937ar seed4172603;
valid saved slice lists only; fixed validated projection cached linearly,
with native-map/projection equality checks. Shared baseline resampling retains
covariance. Save full draws and trial vectors. Select stable empirical covariance
Gaussian quadratic once, otherwise ordinary SSE once, for all N0-N3.
Evaluator calls exact observePhaseV1Population; no duplicated forward model
or behavioral evaluation. Nested fits, full-domain grid, multiple starts,
denser N3 neighborhood, refined profiles, sensitivity SVD and residuals.
Save eight identities, metrics, starts, ratios, profiles, figures and reports.
Scientific decision deliberately awaits runtime and figure review.

## VALIDATED
Accepted calibration runtime found and read from the exact prior output folder:
8/8 new calibration tests in R2023b Update11; code unchanged, no rerun.
Frozen a=0.00021244563475114026; b=0.028151331512432903.
Prior N0 RMSE0.000252611738, Pearson0.819978941, Spearman0.638600568, signs8/8.
Ratios data [1.88513854,2.69520232,2.53951745,6.57134964],
N0 [0.73017240,0.99027052,0.99026636,0.73033415], V0T0,V0T90,V90T0,V90T90.
Main scientific discrepancy is high-contrast empirical amplification.

Read saved donor from januaryBaselineCalibration.mat using a standard-library
MAT parser: N0 gOpto1=0.05926234438084618 etaNorm=6.136021842679357;
frozen g2=1.0436616252684185 g3=9.904467801425964.
Bounds inherit saved production config and preserve g1<=g2:
g1 [0,1.0436616252684185], eta [0,10].
New seven MATLAB files: R2023b standalone mlint clean; no MATLAB process launched.
Static R2018b syntax/API review separate from runtime; no runtime compatibility claim.
All new file content has no trailing whitespace.
Repo-wide git diff --check reports only pre-existing mainPipeline.m whitespace,
untouched. Protected peeled tag targets verified:
pre-neural6fe5021f13a4d8bf2843468a06ddeb4a76ceac97;
neural-extractorfb5e2971669b2232656aff872f4f28179a91f400.

## UNRESOLVED
NEW RUNTIME PENDING: four new tests, original-trial bootstrap, actual N1/N2/N3
fits, identifiability, all outputs/figures and scientific decision.
No empirical uncertainty numbers, fitted parameters or fit metrics invented.
Weighting adequacy must be evaluated from saved bootstrap diagnostics.
Preserve conditional uncertainty limitations: fixed calibration/maps/masks,
cross-run drift and calibration uncertainty excluded.
Finite surface search cannot alone prove continuous-domain impossibility.
If N3 fails, characterize residuals only; no architecture expansion.

## Takeover
Continue this milestone from runtime outputs, not provenance discovery.
Read NEURAL_FIT_REVIEW.md; request the single command only if not already run.
Inspect all five PNGs, uncertainty/metrics/ratio tables and full profiles, then
state which requested scientific outcome is supported with identification caveats.
Do not commit until implementation AND runtime outputs have been reviewed.
No push, source writes, September, getUsableTrials, neurometrics or decoder edits.

---

# Current handover — 2026-10-03 (#handover-codex)


## Repository state
Branch: codex/unified-v1-phase
HEAD: 0dc8593fd3ed277de5dbd4527135afbf6cdb770b
Latest commit: Add validated January optogenetic linkage
Annotated tag: unifiedV1Phase-opto-linkage
No push performed. New calibration work is uncommitted/untracked.

## Files changed in the current calibration session
All under models/unifiedV1/neural/:
- BASELINE_CALIBRATION_REVIEW.md
- describeJanuaryPairs.m
- calibrateJanuaryObservation.m
- applyJanuaryObservationCalibration.m
- summarizeJanuaryCalibratedOpto.m
- plotJanuaryCalibratedOpto.m
- runJanuaryCalibratedOpto.m
- validateJanuaryCalibratedOpto.m
- tests/testJanuaryCalibration.m
Local memory: .codex/HANDOVER.md updated (intentionally ignored).
docs/REPO_MAP.md was already updated after eight MATLAB file additions:
462 MATLAB paths indexed. Do not regenerate merely for this handover.

## PROPOSED
After runtime output review, identify whether one existing cluster1 gOpto,
shared across targets/conditions at fixed etaNorm, is the minimal defensible
first neural-constrained fit. Assess normalization, target potency, spatial
recruitment and measurement limitations separately. No fitting authorized yet.
## Next task
Run the ONE new-code milestone below, then inspect baseline calibration,
LOCO, held-out eight-row deltas, diagnostics and both QC figures. Complete
scientific diagnosis/minimal fit proposal from those results; do not fit yet.
Do not repeat provenance, linkage extraction or accepted old test suites.

    addpath('Y:/users/PK/colStimPipeline/models/unifiedV1/neural');
    validateJanuaryCalibratedOpto('C:/Users/pt8363/.codex/visualizations/2026/10/02/01a0ff05-f273-7de3-8f87-0564f8116101/january-calibrated-opto');

## IMPLEMENTED
- Linkage reviewed and checkpointed as 0dc8593 with annotated
  unifiedV1Phase-opto-linkage. Six files only, accepted6/6 runtime;
  EOF whitespace cleaned only. No push; all older protected tags preserved.
- User explicitly authorizes observation-unit OLS on no-opto R2, then held-out
  fixed-model R4 test. Prior scale-related stop is superseded by this request.
- New helpers fit one global a,b from every eligible R2 condition (expected11),
  include scale-only/LOCO sensitivity, guard nonpositive slope and leakage,
  freeze calibration before accessing R4 effects, compute b*rawdelta and seven
  diagnostic groups plus plots. No mechanism/decoder parameters fitted.
- Same first configured saved upstream parameter donor (Columnar cluster1 f=.7)
  as prior canonical forward table; no decoder weights/noise or ranking.
- New code/docs under neural only; remains uncommitted.
  Read BASELINE_CALIBRATION_REVIEW.md for exact definitions/output contract.

## VALIDATED
- Existing observation25/25, forward8/8, linkage6/6 accepted and unchanged.
- New eight calibration tests written; standalone R2023b mlint clean.
  NEW RUNTIME PENDING. No numeric a,b or held-out model metrics claimed.
- R2 native512x512x11 and R4 native512x512x22 preserved in january-linkage MAT;
  no source/map/operator changes. R2referencegreen; R4savedgreen3 transform.

## UNRESOLVED
- Runtime a,b, baseline residual/LOCO stability, held-out errors and diagnosis.
- Stop if primary b<=0; do not evaluate R4 or flip sign.
- Even positive b assumes baseline affine transfer generalizes to opto and
  stable cross-run measurement. No physical model-to-imaging map introduced.
- Ready for first neural fit:NO pending runtime/review; propose minimal
  existing cluster1 gOpto only if results support it. No mechanism fit yet.
- Eight new MATLAB files: describeJanuaryPairs, calibrateJanuaryObservation,
  applyJanuaryObservationCalibration, summarizeJanuaryCalibratedOpto,
  plotJanuaryCalibratedOpto, runJanuaryCalibratedOpto,
  validateJanuaryCalibratedOpto, tests/testJanuaryCalibration.
- Preserve tags: pre-neural6fe5021, neural-extractorfb5e297,
  neural-observationd01b252, forward-bridge7395c0a, opto-linkage0dc8593.
- No push; no September or legacy/getUsableTrials changes.

Takeover: Read this section and BASELINE_CALIBRATION_REVIEW.md; consume the
user runtime result and inspect exported outputs. Do not rerun unchanged code.

---

# Current handover — 2026-10-03 January opto linkage

## Next task
Resolve the missing model-population -> widefield measurement assumption/conversion
before full quantitative opto comparison or fitting. R2 green association is resolved. The linkage milestone completed: six tests passed and R2 extraction/projections are saved. Do not rerun unchanged suites.

Read models/unifiedV1/neural/OPTO_LINKAGE_REVIEW.md for the complete current state.
Do not repeat settled provenance or the completed exact pattern-source trace.

## IMPLEMENTED
- Scoped validated bridge checkpoint committed as 7395c0a8c345c98fce44f4eb6d387d37381660b6.
- Annotated tag unifiedV1Phase-neural-forward-bridge, no push.
- All 22 R4 labels resolved: NONE c1/2; T0 odd c3:21; T90 even c4:22.
  Producer orientation*100 rule + saved block36 orts + exact source/run4 SHA256s.
- R2 baseline confirmed by saved metadata and all-black exact LumSeries raster.
- Exact visual groups (R2,T0,T90): (2,3,4), (6,11,12), (7,13,14), (11,21,22).
  Only contrasts0/40 match; no interpolation.
- Five new MATLAB files implement audited parser, exact matcher, unchanged-extractor
  R2 wrapper and one validation milestone. They remain uncommitted.
- Metadata linkage CSVs already exported in task-local january-linkage.
- User confirmed R2 uses green_binned.bmp; new wrapper projects unwarped reference weights. R4 retains green3 transform. Eight matched empirical differences are saved; all four T0 differences negative and all four T90 positive.
- Measurement definition/physical-grid limitations and conditional minimal fit documented.
  User's measurement stop condition applies: phases5–7 full opto diagnostics not executed.

## VALIDATED
- Accepted unchanged 25/25 observation tests and 8/8 bridge tests from user R2023b.
- New MATLAB files pass standalone R2023b mlint and 6/6 interactive tests in R2023b Update11. Full linkage/extraction milestone completed; code unchanged afterward.
- Model grid centers -4..4mm at .08mm; no calibrated empirical origin/rotation.
- R2 source DataTrial512x512x132; saved valid counts twelve each across11conditions.
- Earlier protected tags unchanged; no model/source data/legacy code edits.

## UNRESOLVED / PROPOSED
- Need fixed scientifically justified mapping from spatial reference-weighted dF/F
  to uniform model 90-minus0 SF/class marginal. No model-to-dF/F scale exists.
  No mixed-unit residuals or fit to bypass this.
- R2 green association resolved explicitly by user: green_binned.bmp. No R4 green3 transform on R2.
- Runtime milestone COMPLETE. Inspected eight-row empirical CSV and saved HDF5 arrays: R2 512x512x11, R4 512x512x22. No rerun required.
- Ready for first neural-constrained fit: NO. No fitting or push.
- New files: parseJanuaryPatternIdentity.m, matchJanuaryVisualConditions.m,
  extractJanuaryBaseline.m, validateJanuaryOptoLinkage.m,
  tests/testJanuaryOptoLinkage.m, OPTO_LINKAGE_REVIEW.md (all under neural).
- Protected checkpoints: pre-neural6fe5021; neural-extractorfb5e297;
  neural-observationd01b252. Preserve all existing tags.

Takeover: Read this current section and OPTO_LINKAGE_REVIEW.md. Continue from
the explicit measurement decision; all current runtime results are accepted.
Do not repeat projector identity discovery, launch standalone MATLAB or fit yet.

---

# Unified V1 Codex working handover

Local working-state memory; intentionally uncommitted. Read before discovery.
Stable references: docs/UNIFIED_V1_PROVENANCE.md and docs/EXTERNAL_PATHS.md.
Do not rediscover settled trial/spatial provenance. No broad network scans.

## Branch and protected checkpoints

Branch: codex/unified-v1-phase.
HEAD: d01b252e556e8222f36f62b589397e1b5ba2ca15.
New annotated checkpoint: unifiedV1Phase-neural-observation -> same HEAD.
Commit: Add January neural observation layer (10 intended files only).
No push. Unrelated pre-existing changes/index content untouched.

Protected unchanged peeled targets:
- unifiedV1Phase-pre-neural -> 6fe5021f13a4d8bf2843468a06ddeb4a76ceac97
- unifiedV1Phase-neural-extractor -> fb5e2971669b2232656aff872f4f28179a91f400

## IMPLEMENTED / observation checkpoint

Committed eight observation MATLAB/test files + README + OBSERVATION_REVIEW.md.
Scientific/static R2018b review clean. No executable observation code changed
from reported 25/25 R2023b validation. Final observation QC regenerated/inspected.
22 native 512x512 condition maps, 220 physical / 219 saved-valid slices,
c3=9 contributors and all others=10. Transformed ROI=107052 pixels;
weight absolute sum=195.62600800759841. Full trial/slice provenance retained.
No legacy code, neurometrics, protected tags or behavioral fits modified.

## IMPLEMENTED / fixed forward bridge (uncommitted)

New files under models/unifiedV1/neural/:
- prepareJanuaryNeuralDataset.m
- observePhaseV1Population.m
- loadJanuaryPhaseV1Checkpoint.m
- runJanuaryNeuralForwardComparison.m
- summarizeJanuaryForwardComparison.m
- plotJanuaryNeuralForwardComparison.m
- validateJanuaryNeuralForwardComparison.m
- tests/testJanuaryForwardBridge.m
- FORWARD_COMPARISON.md (full architecture/results/fitting specification)

Preserves all 22 maps/reference/mask/condition identities/counts and contributing
vectors. Fixed forward uses existing buildPhaseV1Encoder outputs; no second
encoder, optimizer, decoder ranking or unsupported 101->512 spatial resampling.
Exact saved session metadata maps January R4 to session 113, block 36, cluster 1.
Final existing checkpoint:
outputs/unifiedV1PhaseFinal/final-20261001_005304_882/final-results.mat
Source metadata: canonical Chip/Meta/summary/statisticsL-final43.mat.
All three configured primary frozen donors at fComplex=0.70 remain separate:
Columnar, FeatureSF, FeatureSFPhase. No neural-based selection/ranking.

## VALIDATED — completed 2026-10-03

Interactive user MATLAB R2023b Update 11: **8/8 bridge tests PASS**, then actual
fixed January forward execution completed. Saved outputs and both QC PNGs read
and visually inspected. No MATLAB code changed after that passing run.
Existing 25/25 observation tests remain accepted; do not rerun for reassurance.

Earlier bounded repairs, now covered by passing runtime:
- Typed/preallocated summary structs replace fieldless struct([]) appends.
- Exact scalar session labels support row/column char vectors, scalar strings
  and finite integer numeric scalars; empty/aggregate multi-run entries cannot
  match an exact session. Regression includes numeric scalar and duplicate-R4
  rejection. No ANY-based guessing.

All eight bridge files passed standalone mlint without messages. Static R2018b
compatibility checked separately; no R2018b runtime claim. No standalone MATLAB
process launched for this pass. No optimizer or scientific input writes.
Ignored docs/REPO_MAP.md fast-regenerated after eight added MATLAB files:
449 indexed/nonignored paths. No structural change during later repairs.

## Actual first comparison results

All 22 native 512x512 maps remain in the saved forward MAT; 219 valid slices.
Normalized empirical projection range: -0.00166917181217431 to +0.00342105236102302.

Visual-component-only descriptive results, same to displayed precision for all
three frozen donors:
- pooled N=22: Pearson 0.93176; Spearman 0.93977; nonzero signs 15/16;
- saved 0-degree N=12: Pearson 0.88513; Spearman 0.84614; signs 7/8;
- saved 90-degree N=10: Pearson 0.95399; Spearman 0.91088; signs 8/8.

Higher contrast gives more negative 0-degree and positive 90-degree responses
in model/data. No global sign reversal. c6 (0 degrees, contrast8) has a small
positive data projection versus negative visual-only model. Data high-contrast
90-degree magnitudes exceed 0-degree magnitudes; visual-only model is symmetric.
Duplicate visual inputs differ in data but have identical counterfactual model
values. Do not attribute those differences to specific opto targets yet.

These correlations are exploratory: empirical projection/model marginal differ
in units/readouts, repeated inputs are not independent contrast samples, and
active opto is omitted. No p-values, amplitude calibration or decoder ranking.
Donors have nearly identical existing lower-bound visualGain=0.01; weights/noise
are excluded and fComplex=0.70 shared, explaining displayed metric similarity.

## Observable and unresolved conditions

Canonical existing path: buildPhaseV1Encoder -> buildPhaseV1Cache -> predictPhaseV1.
Grid=101x101 x SF [1 2 4 8] x preferred orientation 0:15:165; four simple phases.
a=visualGain*contrast/100.
Q=f*poolC*a^2+(1-f)*poolS*a+etaNorm*gOpto*drivePool+G50.
R=(f*complex*a^2+(1-f)*mean(simple,phase)*a+gOpto*drive)/Q.
P_model=uniform spatial/SF mean of preferred90 minus preferred0 in R.
This is the exact upstream class/phase marginal before behavioral weights/noise.

Saved gain=0 supports no patterned input for c1/2. Other20 have active patterns
but no explicit population-target linkage; no filenames decoded into T0/T90.
Behavioral baseline identity unresolved. All22 visual inputs representable;
only2 zero-contrast/off-pattern rows fully represented with current metadata.
Their matched model is zero; matched correlations/sign agreement undefined.
MatchedModelObservable is NaN for all20 active unresolved rows. ModelObservable
there is the explicitly labeled visual-only counterfactual, not full opto.
No opto-minus-baseline/T0/T90 deltas while identities unresolved.
No calibrated model-grid->imaging registration or neural amplitude/readout bridge.

## PROPOSED fitting specification — not executed

Ready for first neural-constrained fit: **NO**.
First resolve explicit pattern->target-population mapping and a defensible
measurement/readout calibration. Current contrast correlations cannot identify
opto parameters. Conditional minimal candidate: one effective session/cluster
gOpto at frozen etaNorm/fComplex/geometry/visualGain/downstream parameters.
etaNorm is second only with matched no-pattern visual contrast baselines and
separable contrast-dependent opto effects; R4 off rows are both contrast0.
Exclude T0/T90 potency ratio until targets/dose known; spatial/SIRF until
coordinate calibration; all decoder weights/noise/lapse/bias and baseline
behavioral refits. September remains excluded/unresolved. No fit or push.

## Artifacts

Base local directory:
C:/Users/pt8363/.codex/visualizations/2026/10/02/01a0ff05-f273-7de3-8f87-0564f8116101

january-qc/: validated observation MAT, 25-test report, registration/native-map/
projection PNGs and per-condition projection CSV.

january-forward/:
- forwardValidation.txt (8/8 passed), forwardReport.txt
- januaryComparison22Conditions.csv
- januaryNeuralModelComparison.csv (66 rows, three frozen donor cases)
- januaryForwardDiagnostics.csv
- januaryNeuralForwardComparison.mat (complete dataset/maps/provenance)
- januaryFixedForwardComparison.png
- januaryConditionTrajectories.png

## Seven-phase status / Next task

Observation checkpoint, canonical dataset, forward trace, initial observable,
supported forward outputs/QC and next-fitting specification are implemented
and validated. Phase5 full active-opto comparison remains blocked by missing
explicit target linkage; Phase6 causal deltas therefore unavailable as allowed
by the metadata condition. First visual-component forward comparison completed.

Await user review and direction on explicit target linkage/readout bridge.
No further MATLAB rerun is needed for unchanged code. Bridge files remain
uncommitted; do not commit/push without further authorization. Do not start
fitting or widen into provenance discovery. If new work is authorized, bound
implementation/static review first and collect runtime into one milestone.

Takeover: read AGENTS/HANDOVER and FORWARD_COMPARISON.md. Observation checkpoint
and first fixed visual-component outputs are complete and tests pass; full
opto linkage/calibration and fitting remain unresolved. Use exact artifact
paths; no audits, broad scans, standalone MATLAB retries, fits or pushes.
