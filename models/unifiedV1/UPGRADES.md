# Unified V1 upgrades and scientific decisions

## Completed / validated
- Neural trial extraction and canonical provenance; pooled-C0 empirical milestone.
- Frozen upstream comparison and existing-architecture feasibility test.
- Mechanism localization, exact matched-effect decomposition, congruent loss-ordering localization.
- Phase/class diagnostic and runtime validation. Local checkpoint:
  `unifiedV1Phase-mechanism-localization` -> `faffe8a40be7bfa084e26f901c0191713bfbb393`.
- Empirical neural–behavioral contrast bridge implemented and runtime tested (12/12 checks);
  old R4 output preserved; canonical R3/full42 update passes20/20 targeted checks and awaits review.

## Current fundamental task - scientific review stop
Review the verified R2/R3 canonical neural bridge and full usable L-chamber targets.
R4 is retained as a Cluster1 sensitivity case; its canonical interpretation is superseded.
R3 net modulation is negative4/4; combined -0.01179813 dF/F,
CI [-0.01768822,-0.00593034]. Signed modulation is congruent-negative / incongruent-positive
at the point level; combined -0.00007950, CI [-0.00027827,+0.00012309].
The old empirical requirement for signed-positive4/4 does not survive R3.
Full42 behavior has Cluster2 N17, bias19.09 +/-8.46 pp (primary power-matched target).
The saved20-column subset remains separate (Cluster2 N7, bias17.98 +/-7.76 pp).
20/20 new targeted Python tests pass; figures reviewed. All new work UNCOMMITTED.
Recommendation: gather one more diagnostic before deciding on architecture.
The proposed next diagnostic is power-matched frozen Cluster2 residuals plus R2 visual-only
predictions under unchanged calibration uncertainty; transport across power remains unvalidated.
Do not run it before scientific review. No model/decoder fit or new mechanism now.
Reviews: R3_CANONICAL_PROVENANCE_REVIEW.md, R3_NEURAL_BEHAVIORAL_BRIDGE_REVIEW.md,
L_CHAMBER_BEHAVIORAL_TARGET_REVIEW.md under models/unifiedV1/neural/.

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
