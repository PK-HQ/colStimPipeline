# Unified V1 upgrades and scientific decisions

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
See [phase/CV review](decoderComparison/PHASE_BASIS_AND_DATE_VALIDATION_REVIEW.md) for provenance,
all21 held-date scores and the exact missing-term gate. Stop; no further modeling.

## Completed / validated
- Neural trial extraction and canonical provenance; pooled-C0 empirical milestone.
- Frozen upstream comparison and existing-architecture feasibility test.
- Mechanism localization, exact matched-effect decomposition, congruent loss-ordering localization.
- Phase/class diagnostic and runtime validation. Local checkpoint:
  `unifiedV1Phase-mechanism-localization` -> `faffe8a40be7bfa084e26f901c0191713bfbb393`.
- Empirical neural–behavioral contrast bridge implemented and runtime tested (12/12 checks);
  R4 sensitivity retained; canonical R3/full42 correction validated20/20 and locally checkpointed.

## Current fundamental task - common Reference decoder comparison
Canonical result remains BLOCKED: validated R2 signed calibration used Cluster1
visualGain0.010000002423038513; no validated Cluster2/R2 calibration exists.
Proper Cluster2 R3 parameter optimization is unsupported in that framework.
No calibration/architecture change; uncertainty alone does not reopen the encoder.

Supplementary R4-to-R3 legacy-calibration sensitivity is runtime validated:
4/4 adapter tests,36 static/provenance checks and21 result-closure checks pass.
Gain-only gOpto1=0.6062235421/eta6.1360218427 captures nearly all improvement;
joint g0.5952772527/eta5.5469616363 improves objective by0.00764067 and remains
weakly identified across eta[0,10]. These NONCANONICAL sensitivity states are
ineligible decoder donors. See neural/R3_LEGACY_CALIBRATION_SENSITIVITY_REVIEW.md.
Supplementary local checkpoint d931cf8/tag unifiedV1Phase-r3-legacy-calibration-sensitivity is complete; no push.

User separately chose the saved Reference FULL vector from historical
januaryNeuralFit.mat result.FrozenFullParameters (hash a6f32180ffdcb4ee753ebe9a2796d81cb11f88991d9433a1254cafdb62eaed6f).
Cluster2 visualGain0.0284914350460654, gOpto2=1.0436616252684185,
etaNorm6.136021842679357, fComplex0.70 are the common fixed reference,
not an R3 optimum. Preserve the saved three-power vector identically across
Columnar/FeatureSF/FeatureSFPhase; fit only their existing cluster sigmaRel.
All42 L blocks (9/17/16) require actual completed-response counts and exact
trial/block provenance; shared-baseline likelihood counts must not be duplicated.
The common driver, tests and plots are complete; bounded interpretation/robustness
review is complete. No further model development is authorized in this phase.
No fourth family, upstream refit, September neural use, new mapping/mechanism or push.
Jan31 checkpoint3eb75b8/tag is complete; protected checkpoints unchanged.

## Completed decoder comparison / bounded interpretation - 2026-10-06
Saved common Reference/full42 comparison completed in interactive R2023b Update11:
8/8 new tests pass, all three fits and five PNG/SVG pairs generated and reviewed.
Exactly3 decoder parameters per family, zero upstream parameters; identical saved
full three-power state SHA2562de9e0a08de5ac0325c2f96fbc4776d45ddf7daa4809a63d0e3566b9b5d1c465.
Count NLL: Columnar6180.303774, FeatureSF6288.958066, FeatureSFPhase6169.278494.
FeatureSFPhase deltaNLL11.025280 / conditional deltaAIC22.050560 over Columnar;
its gain comes from incongruent trials (+15.992), offset by baseline(-4.221)
and congruent(-0.746), chiefly at contrasts0-20percent. All noise fits interior.
All42 actual behavior:1188 unique conditions/11801 choices, groups9/17/16;
shared baselines enter once. Prior1817 reconstruction/12 Python/20 donor checks
remain valid;53 new runtime/likelihood/source/influence closure checks and6 new
independent shared-source influence tests pass. No scientific MATLAB source changed.

FeatureSFPhase is conditional full-data best, NOT a robust winner over Columnar.
Fixed-fit50,000 stratified block resamples span[-10.238,34.191]deltaNLL; date
resampling[-12.453,35.101].22/42 block contributions positive; every single overall
block/date deletion retains preference but two influential August blocks reverse it.
Cluster2 pointdelta+2.129 and Cluster3+4.434 both fragile to single-block deletion.
August contributes+16.315; September-4.408, January+0.233, February-1.115.
Excluding August favors Columnar. These are behavioral diagnostics, not held-out CV.
FeatureSFPhase vs FeatureSF phase-mask contrast is more stable (delta119.680,
block range[67.469,173.131]); SF2 restriction alone is insufficient. Both retain
identical SF2 complex weights. Phase selection also changes total simple mass and
relative complex contribution, so biological phase/simple-cell causation is not
separately identifiable with these three families. Qualify "labeled-line-like"
as a model description; prefer "feature-selective population readout."

See decoderComparison/COMMON_REFERENCE_DECODER_INTERPRETATION.md and the hashed
interpretation/ outputs. The earlier conditional robust-win checkpoint condition was NOT
met. The user now authorizes a local checkpoint of completed analysis/unresolved
identifiability; it is not a robust-winner checkpoint.
Supplementary d931cf8/tag and protected checkpoints unchanged. Upstream YES -
remain provisionally frozen; canonical properCluster2 calibration block unchanged.
No fourth family, latent gain, upstream reopening, new calibration/mechanism or push.
Stop: interpretation/robustness analysis complete; no additional modeling authorized.

## Later fundamental/model tasks — only if justified by the bridge
1. Determine whether an upstream architecture change is necessary.
2. Identify the smallest mechanism consistent with both neural responses and actual behavior.
3. Establish identifiability before fitting any new parameters.
4. Freeze the final upstream encoder.
5. Compare behavioral decoder families using measured behavior as the primary reference.

## Nice-to-have / later
- Across-block effective opto variability: exact stimulated columns, expression/Gaussian overlap,
  position relative to footprint, and animal/brain state; no latent block gains in this phase.
- Explicit O0/O90 delivered-power asymmetry, without arbitrary pattern-specific gains.
- Optimal/ideal decoder comparison after the empirical bridge.
- Continuous log-SF bandwidth; simple/complex distribution sensitivity; measured SIRF.
- Expression calibration covariates; held-out and model-recovery analyses.

## Working invariants
Visual drive should strengthen with contrast; delivered opto drive stays fixed per pattern.
Effective neural influence may attenuate as visual drive increases. Congruency emerges
from where generic inputs land, not from separate equations or gains. Iso/ortho is visual
referenced; physical C0 has no visual orientation or congruency. Reference, Opto-gain fit,
Normalization fit and Joint fit are historical model states, not power clusters.
No new architecture, decoder fit, neural-state fit, calibration, spatial mapping, or push is authorized.
