# Common saved Reference decoder comparison - runtime complete, robustness reviewed

## Accepted scientific stopping point and local checkpoint - 2026-10-06

**FeatureSF is strongly disfavored. FeatureSFPhase has the best aggregate full-data likelihood, but its advantage over Columnar is not robust across independent blocks/dates. Held-out validation remains mixed, and existing provenance-preserving analyses do not uniquely distinguish the two. Do not claim a proven phase-selective or labeled-line decoder.**

Full-data NLL: Columnar6180.303774, FeatureSF6288.958066,
FeatureSFPhase6169.278494. Conditional date-held-out deltaNLL+13.880107
(Columnar minus FeatureSFPhase), FSP11/21 date wins and21/42 secondary block
wins. Canonical20240126R3 delta+0.010904 is effectively tied; broader January
Cluster2 delta-4.520926 favors Columnar. The saved Reference was historically
estimated on overlapping behavior; this CV validates noise-refitted readouts
conditional on that Reference and fixed power bands.

Historical phase artifact provenance is resolved: `result` in
`outputs/unifiedV1Phase/mechanism-localization/januaryMechanismClassPhase.mat`,
produced by `neural/traceJanuaryMechanismClasses.m`, preserves full spatial
class/phase arrays. Frozen/basis/artifact hashes validate and the lineage reaches
the identical accepted full Reference vector. Its saved responses nevertheless
use Cluster1 visualGain0.010000002423038513/gOpto0.05926234438084618 at C0/C40.
The nonzero-contrast audit is **blocked specifically by missing persisted
decomposed complex/simple visual normalization terms for the accepted Cluster-2
Reference state and behavioral contrasts**. The combined historical pool cannot
supply those terms. Do not regenerate `normalize(...)`, transport the Cluster1
artifact, infer/fit missing coefficients, add another family or latent gain, or
reopen upstream. C0 diagnostic controls remain exactly identical with frozen FSP
noise; no phase-identity claim follows from C0.

The user authorizes a local checkpoint of this completed comparison and unresolved
identifiability, named `unifiedV1Phase-decoder-comparison-unresolved-identifiability`. It is not a robust-winner or phase-selectivity
checkpoint. No push. Existing runtime, data and figure validation remain accepted;
only lightweight Python/static closure checks run at checkpoint. Earlier milestone
statements below about CV availability/checkpoint authorization are superseded.
See [phase/CV review](PHASE_BASIS_AND_DATE_VALIDATION_REVIEW.md) for provenance,
all21 held-date scores and the exact missing-term gate. Stop; no further modeling.

2026-10-06. Runtime completed: 8/8 new tests pass in R2023b Update 11; all three fits
and five figure pairs exist. FeatureSFPhase has the best conditional full-data score,
but no robust winner over Columnar is established. See
COMMON_REFERENCE_DECODER_INTERPRETATION.md for53 closure checks, block/date robustness
and the bounded scientific interpretation. Earlier implementation details follow.

## Scientific state and completed supplementary checkpoint

Proper Cluster-2 R3 neural refresh remains blocked: the validated R2 signed affine
predictor used Cluster-1 visualGain0.010000002423038513. No Cluster-2/R2 calibration
or new measurement mapping is inferred. The accepted R3 legacy-calibration sensitivity
is supplementary only: gain-only captures nearly all improvement, joint eta spans
[0,10], and no sensitivity state is an eligible donor.

Supplementary local commit d931cf88d6c17a5aa0763c79fd02ebdfbd336353, annotated tag
unifiedV1Phase-r3-legacy-calibration-sensitivity. Validation: 4/4 accepted interactive
MATLAB adapter tests;36 static/input checks;21 MAT/CSV/result-source closure checks.
Original MATLAB transcript/optimizer-message whitespace is retained in checkpoint
artifacts; source diff checks are clean. Protected tags and Jan31 checkpoint unchanged.
Nothing pushed. See neural/R3_LEGACY_CALIBRATION_SENSITIVITY_REVIEW.md and
outputs/unifiedV1Phase/r3-legacy-calibration-sensitivity/sensitivityClosure.json.

## Exact common donor and power convention

Source: C:/Users/pt8363/.codex/visualizations/2026/10/03/01a1039d-e74e-7133-9bfb-73c23559d970/january-neural-fit/januaryNeuralFit.mat
MAT field: result.FrozenFullParameters.
SHA256: a6f32180ffdcb4ee753ebe9a2796d81cb11f88991d9433a1254cafdb62eaed6f.
Cluster-2 reference: visualGain0.0284914350460654; gOpto2=1.0436616252684185;
etaNorm6.136021842679357; fComplex0.70. This is the explicitly selected saved
Reference comparison state, not a demonstrated optimum for canonical R3.

The common upstream vector is the full saved power-dependent Reference:

| Power band | Frozen visual gain | Frozen opto gain |
|---|---:|---:|
| Cluster1 | 0.010000002423038513 | 0.05926234438084618 |
| Cluster2 (primary) | 0.0284914350460654 | 1.0436616252684185 |
| Cluster3 | 0.0688352518789064 | 9.904467801425964 |

eta/fComplex are shared. This preserves the existing three-power dependence
without fitting any upstream parameter. Identical donor/vector supplied to all
families. Historical q(4:6) decoder noise is ignored, then fitted separately.
Upstream SHA256 of IEEE-double [q(1:3),q(7:10),fComplex]:
2de9e0a08de5ac0325c2f96fbc4776d45ddf7daa4809a63d0e3566b9b5d1c465.
The loader rejects every alternate MAT hash before inspecting its contents.

## Compact family audit

| Family | Fixed SF readout | Simple phases | Fitted parameters | Bounds | k |
|---|---|---|---|---|---:|
| Columnar | all1/2/4/8 | 0/90/180/270 | sigmaRel1:3 | [0.01,100] each | 3 |
| FeatureSF | SF2 | 0/90/180/270 | sigmaRel1:3 | [0.01,100] each | 3 |
| FeatureSFPhase | SF2 | simplephase0; complexSF2 retained | sigmaRel1:3 | [0.01,100] each | 3 |

Implementation: buildPhaseV1Cache -> predictPhaseV1; new commonDecoderForwardRows
only selects existing orientation-specific outputs at exact observed native contrasts.
All weights are fixed Gaussian spatial task weights times -cos(2preferred orientation),
with the existing SF/phase subset masks. Class mass is f/n for complex and (1-f)/(4n)
per simple phase; masks do not renormalize mass. All-neuron normalization pools persist.
No free feature weights or fourth family. FeatureSFPhase has the same parameter count.

Cached DV=sum_j[(C_j*a^2+S_j*a+g*O_j)/(QC_j*a^2+QS_j*a+eta*g*QO_j+G50)],
a=visualGain*contrast/100. Correct-choice probability is the existing Gaussian
CDF of correct-signed DV / (sigmaRel*abs(canonicalVisualDV)). Pchoose90 is its
existing nominal-task complement for V0 and itself for V90. Baseline/congruent/
incongruent target lookup remains [0,0;1,2;2,1], with O0/O90 retained explicitly.
At C0 the nominal task label maps choices, but no physical visual orientation or
congruency is claimed. Masking emerges from the unchanged inputs/normalization;
no condition gain or masking parameter is added.

Historical source: outputs/unifiedV1PhaseFinal/final-20261001_005304_882/final-results.mat
SHA2566c1d5efa4680bba959fec28dddceb9a8b8720c0906d1a4032ed49eb00301c4ce.
Exact .70 donor entries are result.best{4}/{5}/{6}. They have DIFFERENT upstream
vectors and fitted10 parameters (7upstream+3noise), with selected20 blocks5/7/8 and
historical nominal20/40 binned counts. These scores/donors are excluded. Detailed
vectors and family audit are exported in provenance/historicalDecoderDonors.csv
and provenance/decoderAudit.csv. No hard-coded R4 assumption exists in the decoder
forward path; the new driver never calls the neural fitter or legacy fit loader.

Existing plotting: plotPhaseV1 / plotPhaseV1Forward colors/line conventions inform
plotCommonReferenceDecoders. Existing phase infrastructure has no held-out/CV path;
no full-data score is mislabelled as held-out. The separate saved-DV date/block
validation refits only noise on training data.

## Actual behavioral dataset

outputs/unifiedV1Phase/common-reference-decoder-comparison/dataset/:
behaviorObservations.csv, behaviorTrials.csv, behaviorMemberships.csv,
behaviorBlocks.csv, behaviorClusterSummary.csv, behaviorDatasetProvenance.json.

42 unique Chip L blocks, groups9/17/16. Explicit exclusion20230811R4.
1188 UNIQUE source conditions,11801 completed choice trials;128 condition sources
are shared baselines. All original TS trial IDs, outcome/correct/choose90 counts,
block memberships, nominal visual and opto orientation, exact contrast, saved
projector settings, existing per-pattern physical power/columns and block-mean
metadata are retained. Baseline physical delivered power/columns are zero; block
context power remains separate. These descriptors never create a new gain/mapping.
Every source TS path/hash is recorded, including the explicitly saved external
baseline links (e.g.20240202R99). No baseline source is guessed.

Behavior responses are Outcome10/11, independently verified against the saved
Header.Outcomes success/failed/total-valid ledger. Imaging rejection lists do NOT
define behavioral counts. Example: R3condition12 retains10 behavioral responses
(9correct), although only9 neural imaging-valid trials exist. This does not alter
or reconstruct neural validity. All42 blocks reproduce the saved summary choice
proportions and condition contrasts. No R chamber or neural September product is used;
September BEHAVIOR remains in the required all42 target.

Shared baselines enter the likelihood ONCE per actual source condition/trial. If a
source baseline is referenced across power bands, its one likelihood prediction uses
the prespecified primary Cluster2 state/noise. Within one band it uses that band.
All block memberships are retained for descriptive plots/effects, where repeated
references do not create extra likelihood trials. This ownership is explicit in CSV
fields; it is not a new model parameter. Baseline-only power panels can therefore
show a reference also used in another panel, while its likelihood remains unique.

Established mean block bias is reproduced (not force-fit):
Cluster1=10.5555555556pp; Cluster2=19.0903361345pp; Cluster3=28.4985119048pp.
Historical equal-condition/nominal40-at-C0 weights are used ONLY to reproduce/report
that descriptive summary, never to create binomial successes/trials in the fit.
No unavailable signed midpoint shift is fabricated.

Visual metadata verifies SF2, size2 and phase0 in every observation, matching the
canonical visual inputs. Physical columns vary1..34.5 while the unchanged model
uses20 matched columns; absolute retinal/cortical spatial transport is not added.
Those limitations are retained in fit provenance and can explain common residuals
without, by themselves, establishing an encoder architecture failure.

## Fit and comparison design

One loadCommonReferenceUpstream call; one actual-count dataset; identical observation
IDs for all families. Assertions/hash records prevent any historical donor substitution.
Only three existing cluster sigmaRel parameters per family are fitted. Deterministic
101-point full-log-domain scalar screening plus local-basin fminbnd refinement retains
endpoints; no extra parameter, stochastic convention, latent gain or upstream fit.

Likelihood: completed-response binomial NLL with omitted combinatorial constants and
original probability clip[1e-10,1-1e-10]. Predict at native contrasts/nominal visual and
target identity before count likelihood; avoid merged nominal counts and5% binning.
Conditional AIC=2*NLL+2*3; conditional BIC=2*NLL+3*log11801. The saved upstream was
historically estimated on overlapping selected20 behavior, and power bands partly
reflect behavioral effects: criteria are conditional on this fixed Reference/banding,
not unconditional model evidence or held-out performance. Separate conditional
date/block noise-refit prediction is now complete, as summarized above.

Outputs cover full-data, Cluster2 primary, Cluster1/3, baseline, congruent/incongruent,
masking, native contrast, dose dependence, O0/O90 asymmetry and exact condition residuals.
Strict predicted Cluster1<Cluster2<Cluster3 is tested per family in doseOrdering.csv;
magnitude error and dose ordering are reported separately. Actual block bias/masking
and O0/O90 summaries are preserved in blockEffects.csv/powerEffects.csv.

## Validation milestone - completed

-1817 real-data reconstruction/provenance checks PASS.
-12 independent Python dataset/choice/shared-source tests PASS.
-20 common-source/family-preservation audit checks PASS.
-9 new MATLAB source/test files pass standalone mlint with no diagnostics.
-R2018b compatibility review uses caxis, print, subplot and ordinary tables; no
newer exportgraphics/tiledlayout/clim/arguments syntax. Modern mlint caxis advice
is intentionally suppressed because the historical target requires caxis.
-8/8 NEW MATLAB runtime tests pass; saved optimizer outputs and all five figure pairs
are present.53 interpretation/provenance checks and6 influence tests also pass.
Existing accepted suites are retained without reassurance reruns.

The following command already completed in interactive MATLAB; do not rerun it:

```matlab
taskRepo = '\\172.17.49.6\data\users\PK\colStimPipeline';
addpath(fullfile(taskRepo,'models','unifiedV1','decoderComparison'));
comparison = validateCommonReferenceDecoderComparison();
```

Default fit folder: outputs/unifiedV1Phase/common-reference-decoder-comparison/fit/.
Existing completed fit is protected from overwrite. The command runs all8 new tests,
then all three families and all five figures, saves exact donor/dataset/code hashes,
Git commit, model/cluster/count metrics, noise profiles, effect tables, and transcript.
No standalone MATLAB launch was attempted. The interactive milestone is complete.

Completed figures (all five PNG/SVG pairs inspected): psychometricCurves.png/.svg,
cluster2OrientationTargets.png/.svg, powerGeneralization.png/.svg,
residualDiagnostics.png/.svg, modelComparison.png/.svg. Count-derived points/95%Wilson
intervals are visually distinct from fitted curves; all axes retain poor fits.
Raw native contrast spacing is labelled exactly; missing residual cells stay visible.
Scientific figure layout/export verification was completed during interpretation.
Numerical MAT results are saved before graphics export to preserve the fits if
graphics require a mechanical repair; no incomplete graphics milestone is claimed.

Decision: FeatureSFPhase best conditional full-data fit (deltaNLL11.025280 over
Columnar), but robust superiority is not established: fixed-fit block/date
resampling spans zero, two-block deletion reverses the preference, and primary
Cluster2/higher-power Cluster3 preferences are individually fragile. No biological
labeled-line mechanism is identified. Upstream YES - remain provisionally frozen.
The earlier conditional robust-win criterion remains unmet. The user explicitly
authorizes the completed-analysis/unresolved-identifiability local checkpoint
without changing that scientific conclusion. See the interpretation review.

## Changed files and preservation

Sensitivity checkpoint contains39 scoped files listed by git show d931cf8 --stat;
canonical neural conclusion remains blocked. The completed decoder checkpoint includes:
- behavior/buildFullLBehaviorDataset.py and behavior/tests/test_full_l_behavior.py;
- decoderComparison/commonDecoderHash.m, loadCommonReferenceUpstream.m,
  commonDecoderForwardRows.m, fitCommonDecoderNoise.m,
  runCommonReferenceDecoderComparison.m, reportCommonDecoderEffects.m,
  plotCommonReferenceDecoders.m, validateCommonReferenceDecoderComparison.m,
  tests/testCommonReferenceDecoders.m, auditCommonReferenceComparison.py, this review;
- machine-readable dataset/provenance under common-reference-decoder-comparison;
- UPGRADES/HANDOVER and cheap generated REPO_MAP readiness updates.
No existing scientific decoder definitions, legacy analysis, usable-trial utility,
source animal data or unrelated working-tree changes were modified. The completed unresolved-identifiability phase now has explicit user authorization
for a local checkpoint; it does not certify a robust winner. No protected tag
movement or push.
