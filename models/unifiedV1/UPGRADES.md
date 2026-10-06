# Unified V1 upgrades and scientific decisions

## Completed / validated
- Neural trial extraction and canonical provenance; pooled-C0 empirical milestone.
- Frozen upstream comparison and existing-architecture feasibility test.
- Mechanism localization, exact matched-effect decomposition, congruent loss-ordering localization.
- Phase/class diagnostic and runtime validation. Local checkpoint:
  `unifiedV1Phase-mechanism-localization` -> `faffe8a40be7bfa084e26f901c0191713bfbb393`.
- Empirical neural–behavioral contrast bridge implemented and runtime tested (12/12 checks);
  R4 sensitivity retained; canonical R3/full42 correction validated20/20 and locally checkpointed.

## Current fundamental task - January31 visual transport provenance STOP
Accepted held-out calibration diagnostic14/14 checkpointed at
3c44091e402f04f32a1ea3409d7c3fc6aba6e4df, annotated local tag
unifiedV1Phase-heldout-calibration-transport. No push; earlier checkpoints preserved.
New Jan31 visual-only transport audit is complete and UNCOMMITTED;13/13 Python tests PASS.
Decision exactly C. PROVENANCE INSUFFICIENT: native R2 session-green/grid binding cannot
be independently established. No signed response, prediction, residual or posthoc fit computed.
Jan31R2 native512x512x110,144TS trials,110saved-valid (10/condition);frames4:10,
anchor/normalization1:3,20Hz. Actual contrasts0/8/11/15/40, no patterned opto.
Jan31R0 labels/crop/88413pixel SNR mask pass; mask equals summaryblocks38/39.
Existing Jan31 affine is identity but source/target and baseline binding absent; no Jan26T reuse.
Saved R4/R5 entries116/117 specify reference115,green2,baseline2; R2 lacks its own entry/green.
Nested R2 VDaq.refimg names Jan26green: producer confirms GUI reference only, not registration.
Frozen a0.000212445635,b0.0281513315124 preserved; original/Cluster2-on-same-R2
RMSE0.000271775/0.001480355 retained; Jan31 metrics explicitly unavailable (evaluatedN0).
The needed evidence is an independent Jan31R2 camera/green binding plus existing supported
reference-to-native mapping or documented unchanged reference grid; do not invent registration.
Read neural/JAN31_VISUAL_CALIBRATION_TRANSPORT_REVIEW.md and output provenance audit.
CanonicalR3/Cluster2 and full L-chamber behavior remain primary; net attenuation robust;
R3 congruent-negative/incongruent-positive points; R4 low-power sensitivity, no universal+ rule.
No architecture conclusion, parameter fit, model/decoder/calibration/mask change, or push.
Stop for scientific review; do not begin another analysis or checkpoint this new phase.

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
