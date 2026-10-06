# Unified V1 upgrades and scientific decisions

## Completed / validated
- Neural trial extraction and canonical provenance; pooled-C0 empirical milestone.
- Frozen upstream comparison and existing-architecture feasibility test.
- Mechanism localization, exact matched-effect decomposition, congruent loss-ordering localization.
- Phase/class diagnostic and runtime validation. Local checkpoint:
  `unifiedV1Phase-mechanism-localization` -> `faffe8a40be7bfa084e26f901c0191713bfbb393`.
- Empirical neural–behavioral contrast bridge implemented and runtime tested (12/12 checks);
  R4 sensitivity retained; canonical R3/full42 correction validated20/20 and locally checkpointed.

## Current fundamental task - held-out transport review stop
Validated R3/full42 correction checkpoint fb1de648cd3fddc3ea89e95beea1b3d7d6edf883,
annotated unifiedV1Phase-r3-canonical-behavioral-target; no push. Earlier tags preserved.
Held-out calibration diagnostic now complete,14/14 targeted tests pass, UNCOMMITTED.
Calibration is genuinely R2-only (11 conditions), a0.000212445635,b0.0281513315124;
no R3/R4 opto neural data used. No replacement calibration or upstream/decoder fit.
Reference Cluster2 predicts R3 effects inside3/6 marginal CIs and modulations inside3/4;
six-effect simultaneous consistency fails conditionally (7.138 vs2.603 threshold).
Independent R2 visual-only RMSE rises from0.000271775(Cluster1 donor) to0.001480355
(Cluster2 donor); cross-power observation/gain transport is unresolved.
R11 same-day Cluster1 sensitivity passes saved trial/window/mask/bitmap chain; native
trial bootstrap seed4172605/5000 shares baseline positions, new code never refits parameters.
R3/R11 congruent-negative/incongruent-positive point pattern agrees; R11 V90/O0 positive
modulation is resolved. R4 all-positive pattern is not representative across these runs.
Model net attenuation sign agrees12/12; raw model net units remain uncalibrated.
Other Cluster2 neural files exist but their distinct signed-coordinate chains are unvalidated.
Recommendation: NEED ONE SPECIFIC DATA CHECK. Independently test saved Cluster2 visual-only
transport on20240131R2 after verifying its existing reference/session projection chain
(reference115,green2 forR4/R5,alignment97). Existing baseline native/TS and registration
products found. Do not begin this check before scientific review.
Review HELD_OUT_CALIBRATION_PROVENANCE_REVIEW.md and HELD_OUT_NEURAL_TRANSPORT_REVIEW.md.
Full42 behavior unchanged (Cluster2 N17,19.09+/-8.46pp); no decoder fit.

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
