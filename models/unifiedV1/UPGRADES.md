# Unified V1 upgrades and scientific decisions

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
A clearly supplementary local checkpoint/tag is authorized; no push.

User separately chose the saved Reference FULL vector from historical
januaryNeuralFit.mat result.FrozenFullParameters (hash a6f32180ffdcb4ee753ebe9a2796d81cb11f88991d9433a1254cafdb62eaed6f).
Cluster2 visualGain0.0284914350460654, gOpto2=1.0436616252684185,
etaNorm6.136021842679357, fComplex0.70 are the common fixed reference,
not an R3 optimum. Preserve the saved three-power vector identically across
Columnar/FeatureSF/FeatureSFPhase; fit only their existing cluster sigmaRel.
All42 L blocks (9/17/16) require actual completed-response counts and exact
trial/block provenance; shared-baseline likelihood counts must not be duplicated.
Complete one common driver, meaningful tests and diagnostic plots; stop after
comparison or at ONE documented interactive MATLAB runtime gate.
No fourth family, upstream refit, September neural use, new mapping/mechanism or push.
Jan31 checkpoint3eb75b8/tag is complete; protected checkpoints unchanged.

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
