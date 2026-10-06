# Common Reference decoder interpretation and robustness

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

2026-10-06. Completed comparison validated: 8/8 interactive MATLAB tests,
R2023b Update 11; all saved runtime source hashes unchanged; 53 new result/influence
provenance checks and 6 independent shared-source accounting tests pass.
All five existing PNG/SVG figure pairs were inspected. No scientific MATLAB code,
fitted parameter, upstream encoder, latent gain or family was changed in this analysis.

## Decision

**FeatureSFPhase is the best conditional full-data fit, but no robust winner over
Columnar is established.** The earlier robust-winner checkpoint condition was not satisfied:
block/date resampling spans zero and the primary Cluster-2 preference is fragile.
The user now authorizes a checkpoint of the completed unresolved-identifiability
phase; this does not change the scientific ranking or establish a robust winner.
Do not promote this to a demonstrated biological labeled-line decoder.
Upstream encoder: **YES - remain provisionally frozen**.

| Family | NLL | Conditional AIC | Count-weighted RMSE |
|---|---:|---:|---:|
| Columnar | 6180.303774 | 12366.607548 | 0.186816 |
| FeatureSF | 6288.958066 | 12583.916132 | 0.196999 |
| FeatureSFPhase | 6169.278494 | 12344.556989 | 0.185064 |

All have k=3, zero upstream parameters and interior noise optima. FeatureSFPhase
improves Columnar by 11.025280 NLL, 22.050560 conditional AIC/BIC, or 0.0009343
NLL per completed trial. RMSE improves by 0.00175242 (0.17524 percentage points).
These are conditional in-sample scores, not held-out evidence: the saved upstream
was historically fitted to overlapping behavior. These full-data scores remain in-sample; the separate saved-DV conditional
date/block noise-refit validation is now complete.

## Exact structural audit

| Readout | SF channels (cpd) | Simple RF phases | Complex cells |
|---|---|---|---|
| Columnar | 1,2,4,8 | 0,90,180,270 degrees in every SF | All four SFs |
| FeatureSF | 2 only | 0,90,180,270 degrees | SF2 retained |
| FeatureSFPhase | 2 only | Phase0 only; phases90/180/270 weights zero | Identical SF2 complex weights to FeatureSF |

Source: buildPhaseV1Cache.m, buildPhaseV1Encoder.m, predictPhaseV1.m and the common
row adapter/fitter. All use the same retinotopic Gaussian envelope and signed
-cos(2*preferred orientation) weights over the existing orientation population.
RF phases are explicitly [max(real(q),0), max(-imag(q),0), max(-real(q),0),
max(imag(q),0)], scaled once in the common encoder. All behavior here has stimulus
phase0; this comparison does not demonstrate generalization to other stimulus phases.

Shared: identical full saved three-power Reference vector/fComplex0.70, all-neuron
normalization pools, response scaling, observation IDs/counts, native contrasts,
O0/O90/nominal-task mapping, Gaussian link, probability clip, fitting logic/bounds
and likelihood. Runtime sourceCodeHashes.csv exactly matches current code. Each
family separately fits the same three existing noise parameters, as intended.
The canonical DV used to parameterize noise differs with the readout; it never
rescales readout weights. All optima are interior, so different parameterization
scales have not forced the comparison to different bounds.

No retained subset is renormalized. Per-neuron complex mass is 0.70/n and each
simple phase has 0.30/(4*n). Within the same SF channel, FeatureSFPhase removes
three simple phases but retains the original phase0 mass; it does not reassign
0.30 to phase0. Thus the opto numerator's combined readout coefficient changes
from 1/n to 0.775/n, while the complex visual term and normalization remain
unchanged and the simple visual term uses only phase0. This is an intended
readout consequence, not a hidden gain or implementation change.

FeatureSFPhase versus FeatureSF isolates this implemented phase mask at fixed SF2
and unchanged complex weights: deltaNLL=119.679572. SF2 restriction alone is
insufficient here (FeatureSF is worse than Columnar by108.654292 NLL). Merely
retaining complex cells cannot explain that contrast because both retain exactly
the same complex component. However, the phase mask also reduces total simple
readout mass, increases the relative complex contribution and changes visual/opto
pooling. The three families cannot distinguish biological phase selectivity from
those coupled readout consequences, or isolate a pure simple-only/complex-only
cause. No ablation or fourth family was introduced.

## Where the Columnar advantage is lost

Define delta = NLL(Columnar)-NLL(FeatureSFPhase); positive favors FeatureSFPhase.

| Likelihood partition | Baseline | Congruent | Incongruent | Total delta |
|---|---:|---:|---:|---:|
| Cluster1 | +0.166 | +0.704 | +3.592 | +4.462 |
| Cluster2 | -5.352 | +0.010 | +7.471 | +2.129 |
| Cluster3 | +0.965 | -1.460 | +4.929 | +4.434 |
| All | -4.221 | -0.746 | +15.992 | +11.025 |

The advantage comes from incongruent trials, especially at low contrast; baseline
and congruent performance are slightly worse overall. Contrast delta: C0 -0.792;
(0,10]% +10.724; (10,20]% +7.754; (20,40]% -4.218; (40,100]% -2.443.
C0 congruence labels are nominal task bookkeeping, not physical visual congruence.
Original shared-baseline likelihood ownership is retained throughout these partitions.
Cluster2's existing noise optimum is separable from the other clusters, so its
ranking is not caused by a tradeoff in the jointly reported three-noise objective.

FeatureSFPhase bias=6.130/17.339/30.383pp versus measured10.556/19.090/28.499pp.
It improves Cluster1/2 bias magnitude relative to Columnar, but still underestimates
Cluster1, overestimates Cluster3 and is less accurate than Columnar in Cluster3
mean bias and masking. All three preserve increasing dose ordering. Existing
residual/orientation panels show substantial common residuals; best score is not
an adequacy claim.

## Robustness and date dependence

Fixed fitted noise/upstream throughout; no optimization or held-out CV is claimed.
Shared actual observations enter once. For additive block/date contributions,
shared source scores are split equally among memberships. Deletion additionally
uses the exact union of affected source observations, deleting each once; it can
remove a shared baseline used by other blocks, which is explicitly conservative.
Resampling: 50,000 draws, seed4172606 (date seed+1); block samples stratified9/17/16.
Percentile ranges are descriptive fixed-fit stability intervals, not calibrated
population confidence intervals or posterior model probabilities. Shared baselines,
sessions, overlapping upstream training and date/power/geometry confounding remain.

- Positive contributions in22/42 blocks. Every single block deletion retains the
  overall positive delta: source-union range[5.399,14.577]. Every single date deletion
  also retains it. These are influence diagnostics, not leave-one-block-out refits.
- Largest positive blocks:20230824R4 +5.640 and20230804R1 +5.626 NLL. Their combined
  contribution exceeds the net gain; removing both by source union gives delta-0.109.
- Stratified block resampling: 95% range[-10.238,34.191]; positive83.582% of draws.
  Date resampling: [-12.453,35.101]; positive82.052%. Robust superiority is unsupported.
- Cluster1: delta+4.462, block range[0.896,8.178],7/9 positive block contributions.
- Cluster2: delta+2.129, range[-13.084,18.929],8/17 positive. Removing one influential
  block can reverse it (minimum remaining delta-3.379). Original likelihood ownership
  is preserved; shared sources are allocated within these17 memberships for resampling.
- Cluster3: delta+4.434, range[-9.651,20.599],8/16 positive. One-block deletion can
  reverse it (minimum-1.192). Thus both primary/higher-power point rankings hold,
  but neither is stable under these block diagnostics.
- Month contributions: August2023 +16.315; September2023 -4.408; January2024 +0.233;
  February2024 -1.115. Excluding August reverses the overall preference to-5.290.
  Cluster2 January alone favors Columnar by4.638 NLL. These are date effects in
  behavior, with no September neural input and no attribution of cause to date.
- FeatureSFPhase versus FeatureSF is much more stable: block range[67.469,173.131],
  positive in every draw; date range[66.507,172.484], positive99.998%. This supports
  the implemented phase-mask contrast, not a uniquely identified cellular mechanism.

## Wording

The unqualified proposed sentence is too strong. Recommended:

> With the frozen Reference encoder, the SF2/phase0-selective readout gives the
> best conditional full-data fit, chiefly improving low-contrast incongruent
> behavior, but its advantage over the pooled columnar readout is not robust
> across block and date resampling.

"Labeled-line-like SF+phase readout" is reasonable only as a qualified description
of the model's fixed feature-channel selection. Prefer "feature-selective population
readout." It still pools a spatial/orientation population and retains complex cells;
these results do not identify a biological labeled line, selective anatomical routing,
a simple-cell-only mechanism, phase invariance or a general behavioral requirement
for such selectivity. No robust winner over Columnar, unconditional evidence or
held-out superiority is established.

## Outputs, validation and checkpoint

interpretation/ contains observationAdvantages.csv, nllBreakdown.csv,
blockInfluence.csv, dateInfluence.csv, monthInfluence.csv, pairDeletionInfluence.csv,
fixedFitResampling.csv and interpretationProvenance.json with exact input/code hashes.
Analysis-only code: analyzeCommonDecoderInterpretation.py and
 tests/test_decoder_influence.py (6/6 tests pass). Runtime tests8/8 and53 closure
checks pass; five saved figure pairs visually reviewed, with poor fits visible.
No MATLAB rerun was required. Runtime R2023b evidence does not by itself prove
R2018b compatibility; the prior static compatibility review remains applicable.

The earlier robust-win criterion was not met. The user now explicitly authorizes
a local checkpoint/tag of the completed comparison and unresolved identifiability:
`unifiedV1Phase-decoder-comparison-unresolved-identifiability`. It does not establish
a robust preferred decoder or phase-selective mechanism. Existing supplementary
checkpoint d931cf8 and all protected tags remain unchanged. No push, upstream
reopening, fourth decoder, latent gain or scientific model modification.
