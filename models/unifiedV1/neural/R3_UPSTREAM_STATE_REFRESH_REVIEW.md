# Current interpretation update - 2026-10-06

Proper Cluster-2 R3 refresh remains blocked by verified calibration gate B.
Separately validated legacy Cluster-1-calibration R3 sensitivity is supplementary
and has no eligible decoder donors. See R3_LEGACY_CALIBRATION_SENSITIVITY_REVIEW.md.
User explicitly chose the saved Cluster-2 Reference/full parameter vector for
common-state decoder comparison without claiming R3 optimality. This supersedes
older decoder-stop instructions below; canonical calibration conclusion is preserved.
No new calibration/upstream fit is authorized.

---
Historical gate audit below remains valid; older task-scope instructions superseded.

# Canonical R3 Cluster-2 calibration gate - verified STOP

2026-10-05. **Gate B. No admissible existing neural-fit objective remains.**
The requested Cluster-2 state is verified. No corrected upstream fit or decoder
fit was run, and no preferred frozen parameter state has been selected.
This is a calibration/objective availability issue; it is not an architecture
reopening. The earlier setup question is resolved in favor of Cluster2.

## Exact calibration generation

The actual januaryCalibratedOpto.mat fields are:

- result.CheckpointContext.ClusterID = 1.
- result.FrozenParameterSource.Parameters.visualGain = 0.010000002423038513.
- result.Calibration.Intercept = 0.00021244563475114026.
- result.Calibration.Slope = 0.028151331512432903.

Source code runJanuaryCalibratedOpto selects context.Cases(1), the saved
Columnar/0.70/Cluster1 donor. It calls observePhaseV1Population for each eligible
no-opto R2 condition with donor.Parameters, then passes those ModelRaw values
to calibrateJanuaryObservation. The latter fits unweighted affine OLS on all11
R2 conditions only. The predictor therefore depends on the Cluster1 visual gain;
it is NOT a cluster-independent visual reference. No R3 data entered calibration.
The actual calibration MAT hash matches the already-validated provenance:
6d2f56acffdcf950b27cb5ee0a1962ec48e89b629609c6bbadecd461329d34a2.

The saved Cluster2-on-the-same-R2 table uses the old a,b as an explicitly
unvalidated transport diagnostic, not a new Cluster2 calibration. Its RMSE is
0.0014803553086572155 versus original0.000271775340947249. Neither this table
nor the stopped Jan31 audit establishes a validated Cluster2/R2 observation
mapping. The known accepted result chain and neural MATLAB calibration callers
contain no already-validated Cluster2/R2 calibration path.

Applying the old a,b to the Cluster2 predictor for parameter selection would
violate the user's gate B. The old coefficients remain preserved for their
historical purpose; no new calibration was fitted, particularly not with R3.
They are not used for net activity.

## Exact requested Cluster-2 reference state and prospective bounds

Source januaryNeuralFit.mat, actual field result.FrozenFullParameters, agrees
exactly with result.FrozenContext.FrozenDonor.FullFrozenParameters. MAT hash:
a6f32180ffdcb4ee753ebe9a2796d81cb11f88991d9433a1254cafdb62eaed6f.
This vector retains the historical reference, independent of the old R4-fitted
N1/N2/N3 values. The shared fixed architecture/fraction are unchanged.

| Quantity | Exact reference value | MATLAB vector index |
| --- | ---: | ---: |
| Cluster2 visualGain | 0.0284914350460654 | 2 |
| Cluster2 gOpto2 (passed as parameters.gOpto) | 1.0436616252684185 | 8 |
| Shared etaNorm | 6.136021842679357 | 10 |
| Fixed fComplex | 0.70 | donor.FComplex |

With existing g1<=g2<=g3 ordering and g1/g3 frozen, prospective bounds would be
**gOpto2 in [0.05926234438084618,9.904467801425964]** and **etaNorm in [0,10]**.
The gain interval intersects the saved Phase-V1 production [0,1000] bounds.
These are inherited permissible bounds, not a performed optimization or an
identification result. No free visual gain, pattern-specific gain or parameter
has been added.

## Objective-component audit and why fitting cannot run

The existing makeJanuaryNeuralEvaluator returns only
b*(modelSignedOpto-modelSignedBaseline). fitJanuaryNestedModels compares that
vector with empirical signed dF/F effects using sum((L\residual).^2).
bootstrapJanuaryNeuralDeltas selects L from the covariance when its established
stability gates pass; otherwise it uses an identity L (ordinary SSE). The
fallback still scores the SAME calibrated signed residuals. It does not make
the objective calibration-independent.

| Existing evidence/component | Calibration status | Use in this refresh |
| --- | --- | --- |
| Signed effect Gaussian quadratic / signed SSE | Requires signed model-to-dF/F mapping valid for chosen state | Unavailable under gateB |
| R3 signed measurements and bootstrap intervals | Empirical dF/F; measurements valid without model calibration | Diagnostic only, no parameter ranking |
| R3 net attenuation and its sign | Empirical calibration-independent constraint | Retain sign/relative diagnostic, no magnitude loss |
| Model net magnitude | Raw model units; no net-to-dF/F calibration | No quantitative empirical residual or fit metric |
| Net-sign/relative-change loss | No such component in the existing four-state fitter | Not introduced; new objective prohibited |
| Behavioral count likelihood | Existing decoder-dependent behavioral objective | Not substituted for the neural objective; decoder fitting awaits validated upstream state |

Removing the calibrated signed observable removes the entire existing neural
parameter-selection objective; it does not leave an admissible reduced loss.
A zero/empty loss, sign-violation penalty, scale-free ratio loss, or reused signed
calibration for net would change the scientific objective or units. None was
implemented. Net-sign agreement alone does not identify a unique gain and
normalization state. Existing Reference Cluster2 has negative model net
modulation in all4 pairs, consistent with retained R3 empirical signs, but
this compatibility is not an R3 parameter fit or model preference.

## Four-state status, metrics and selection

| Requested state | gOpto2 | etaNorm | New fitted parameters | Status |
| --- | ---: | ---: | ---: | --- |
| Reference | 1.0436616252684185 | 6.136021842679357 | 0 | Existing reference recorded; not selected as preferred |
| Opto-gain-only | unavailable | 6.136021842679357 fixed | 1 intended | Not fitted: no admitted objective |
| Normalization-only | 1.0436616252684185 fixed | unavailable | 1 intended | Not fitted: no admitted objective |
| Joint opto+normalization | unavailable | unavailable | 2 intended | Not fitted: no admitted objective |

New objective values, fit metrics, optimum boundary behavior, profiles and
identifiability are **unavailable**, not zero. Historical R4 metrics are not
reused as R3 results. Preferred/frozen upstream state for the decoder comparison
is **UNSELECTED**; the Reference state is not chosen merely because it is the
only untouched state. No Columnar/FeatureSF/FeatureSFPhase fitting has begun.

**Upstream architecture: YES - remain provisionally frozen.** Calibration
transport uncertainty supplies no reproducible decoder-independent evidence
requiring an architecture change. This decision does not validate or select a
new parameter state.

The narrow missing prerequisite is an admitted quantitative observation path
for the already-defined neural objective at the Cluster2 state. No already-
validated Cluster2/R2 path was found in the inspected accepted pipeline.
Under the current restrictions this phase stops at its calibration gate.

## Validation, artifacts and preservation

New auditR3Cluster2CalibrationGate.py reads named accepted files only and writes
outputs/unifiedV1Phase/r3-cluster2-calibration-gate/calibrationGate.json plus
fourStateStatus.csv. **11/11 actual-provenance checks PASS**, including exact
MAT hashes, donor equality, parameter indices, oldN0 identity, predictor-gain
mismatch, unchanged coefficients, shared11R2 identities and the explicitly
transported prior table. Code/results/source hashes are saved in the JSON.
No MATLAB process, new bootstrap, optimizer, objective or model mechanism.
Accepted unchanged MATLAB results remain valid; no runtime rerun is requested.

Jan31 commit3eb75b8/tagunifiedV1Phase-jan31-calibration-provenance was not rerun
or modified. Existing pre-neural/neural-extractor tags and all animal data,
native512maps, masks, getUsableTrials, legacy code and unrelated edits preserved.
No MATLAB structural changes, so no repo-map update. No commit/tag created in
this gate audit; the new files and documentation remain uncommitted. No push.

---
Historical initial provenance audit follows. Its pending setup question is
superseded by the user's Cluster2 choice and the verified gateB above.
# Canonical R3 upstream parameter-state refresh

2026-10-05. Provenance verified; refresh and decoder fitting NOT RUN.

The user's latest correction requires the same four-state neural comparison on
20240126R2 baseline / 20240126R3 opto / 20240126R0 orientation reference before
any common-state decoder fit. This supersedes the earlier direction to select
N0 directly and the earlier prohibition on this bounded parameter refresh.
No architecture, new parameter or mechanism is authorized.

## Jan31 checkpoint

The 13 targeted Jan31 Python tests passed again in this session. Its 16 scoped
files were committed as 3eb75b88ce1bb20c4998db3a5cd90e28aa9e2fd0, annotated local
tag unifiedV1Phase-jan31-calibration-provenance. No push. Decision remains
C. PROVENANCE INSUFFICIENT; no Jan31 calibration or model fit was performed.
All unrelated pre-existing working-tree changes were excluded.

## Exact old neural-fit provenance

Saved file:
C:/Users/pt8363/.codex/visualizations/2026/10/03/01a1039d-e74e-7133-9bfb-73c23559d970/january-neural-fit/januaryNeuralFit.mat

SHA256: a6f32180ffdcb4ee753ebe9a2796d81cb11f88991d9433a1254cafdb62eaed6f.

Actual numeric field result.Fit.N0Parameters is exactly
[0.05926234438084618, 6.136021842679357]. It agrees with
result.Fit.Models(1).Parameters and the donor values in
result.FrozenContext.FrozenDonor.Parameters. result.FrozenFullParameters is:

[0.010000002423038513, 0.0284914350460654, 0.0688352518789064,
 0.04034615268076791, 0.11901217907466087, 0.24578811232208428,
 0.05926234438084618, 1.0436616252684185, 9.904467801425964,
 6.136021842679357]

Order: three visual gains, three sigmaRel values, three gOpto values, etaNorm.
Fraction is 0.70. N0 is the unmodified Columnar reference donor, not a neural fit.

Producing path is runJanuaryNeuralFit -> makeJanuaryNeuralEvaluator ->
observePhaseV1Population, with fitJanuaryNestedModels and
bootstrapJanuaryNeuralDeltas. The saved result.Options points explicitly to the
January calibration and linkage MAT files below the 2026/10/02
01a0ff05-f273-7de3-8f87-0564f8116101 visualization directory. The linkage baseline
source is the canonical run2/M28D20240126R2StabIntgS004E010.mat. The evaluator
uses R4Condition identities and linkage.R4Observation; the bootstrap explicitly
loads linkage.R4Observation.Behavior.Source. The reviewed NEURAL_FIT_REVIEW.md
independently records R2/R4, the same result hash, parameters and accepted tests.
Therefore N1/N2/N3 ARE R4-derived. They must not be relabeled as R3 fits.

| Old state | gOpto1 | etaNorm | Old Gaussian quadratic |
| --- | ---: | ---: | ---: |
| Reference N0 | 0.05926234438084618 | 6.136021842679357 | 14.2724105563689 |
| Gain-only N1 | 0.0877547389967783 | 6.136021842679357 | 11.4028276907105 |
| Normalization-only N2 | 0.05926234438084618 | 0 | 13.8566197330897 |
| Joint N3 | 0.0852156428344388 | 0 | 11.2199875213823 |

These are HISTORICAL R4 values; no new R3 values are available yet. Old etaNorm
was weakly identified; its boundary optimum was not evidence that true
normalization is absent.

## Existing comparison definition

The old fit freezes the Cluster-1 visual gain, all RF/geometry/class parameters,
the R2 affine calibration a=0.00021244563475114026 and b=0.028151331512432903,
and downstream readout/noise. It fits only gOpto1 and/or etaNorm. Bounds are
[0, frozen gOpto2=1.0436616252684185] and [0,10]. The objective is the bootstrap
covariance Gaussian quadratic when the existing stability gates pass, otherwise
ordinary SSE, consistently for all four states. It evaluates eight saved
condition differences at exact contrasts 0 and 40. The same bounded scalar
profiles, multistart joint fit, log1p(g) coordinate, full-domain grid, bounds,
profile and sensitivity diagnostics must be retained in a literal substitution.
The existing fitter asserts an eight-observation vector and 8x8 Cholesky factor.
No new sign constraint or old R4 four-positive rule enters this objective.

The accepted R3 cache outputs/unifiedV1Phase/january-r3-canonical/
r3NativeTrialMeans.mat contains per-condition normalized signed trial
projections, including all eight endpoint condition groups, with exact saved
slice/TS identities. Endpoint c12 has nine saved-valid contributors, others ten.
The native 512x512 source, R0 weights, green3 reference/session registration,
mask, frames4:10 and normalization1:3 are already validated. No native maps
need to be modified, warped, interpolated or re-extracted for input preparation.

## Setup question pending before fitting

Literal replacement of R4 observations by R3 preserves the existing Cluster-1
visual gain/calibration and gOpto1 definition. Moving the fit to R3's saved
Cluster-2 upstream state instead uses visualGain2=0.0284914350460654 and
gOpto2=1.0436616252684185, with different ordering bounds and an unresolved
calibration transport treatment. These are different comparisons. A question
was sent to the user to choose the intended setup; no dependent fit or default
state selection has been made while it is pending.

Do not choose a common decoder donor yet. After the setup is resolved, finish
the bounded refresh, static checks and one runtime milestone; review the
four-state results/identifiability, then select one justified exact frozen
state before downstream fitting.

## Decoder and behavior audit evidence retained

The finalized behavioral decoder MAT is explicitly
outputs/unifiedV1PhaseFinal/final-20261001_005304_882/final-results.mat,
SHA256 6c1d5efa4680bba959fec28dddceb9a8b8720c0906d1a4032ed49eb00301c4ce.
Its primary states are family-specific, not one shared encoder. It contains
only the selected20 subset (cluster block counts5/7/8), not full42.
Loading/finalization is explicit file and decoder/fraction selection, not
latest-file selection. runJanuaryCalibratedOpto chooses context.Cases(1), the
first configured Columnar donor; this is not an independent decoder selection.

The accepted full42 archive statisticsL-final43.mat hash was reread and
matches 8e54d82a087dd7c8d7f14b6705dbcd74566cf10c44129fa6840a01781efcb164.
Established full42 counts9/17/16 and means10.5556/19.0903/28.4985pp remain in
l-chamber-behavior-targets. behavioralData contains only gaborContrasts,
percentageCorrect and visualStim. It does not store raw trial counts/IDs;
historical nominal20/40 counts must not be called measured raw totals.
Raw behavioral count availability across all42 has not yet been fully audited.

All three decoder weights are fixed nested tensors in buildPhaseV1Cache:
common task Gaussian * -cos(2*orientation); Columnar allSF/allsimplephases;
FeatureSF SF2/allphases; FeatureSFPhase SF2/simplephase0 plus complexSF2.
No feature family adds free weight parameters. The old fit has10 parameters:
7 upstream and3 downstream cluster sigmaRel. Only those3 noise parameters can
be fitted downstream once a common upstream state is fixed. No CV or AIC/BIC
exists in the inspected phase fitting/finalization path. Historical nominal
20-block NLLs cannot rank the requested common-state full42 comparison.

## Validation and preservation

13/13 Jan31 tests PASS; scoped git diff --check PASS; protected tags retain:
pre-neural6fe5021f13a4d8bf2843468a06ddeb4a76ceac97 and
neural-extractorfb5e2971669b2232656aff872f4f28179a91f400.
No MATLAB process launched; unchanged reported MATLAB tests remain accepted.
No architecture/decoder/calibration/source-data modification or fitting.
An attempted new Python audit file could not be written by apply_patch and was
not created; no partial implementation is claimed. No MATLAB structural file
changes, so no repo-map regeneration. Nothing pushed.
