Superseded by user clarification: disregard fixation-marker size entirely; do not filter, stratify, analyze pre/post size change, or equalize target trial counts. This historical audit is preserved but is no longer a pooling stop. The timing gate is also resolved: unchanged frames4:10 are authoritative. Completed pooled results are in POOLED_C0_REVIEW.md.

# January C0 physical-stimulus audit — required stop

Status: STOP before pooling, resampling, or computing corrected modulation.
The user explicitly required: "If an unexpected physical difference exists, stop and report it."

## Gabor and condition-table identity

Acquisition-era sources:
- \\172.17.49.6\data\Chip\Chip20240126\run2\M28D20240126R2TS.mat
- \\172.17.49.6\data\Chip\Chip20240126\run4\M28D20240126R4TS.mat

All saved condition fields match within R2 conditions2/7, R4 conditions3/13 (T0),
and R4 conditions4/14 (T90), except GaborOrt=0 versus90.
StimCon=0. Size, SF, phase, position, timing, projector image/gain/position,
and TTL settings match within each pair. Description also matches.
For all63 underlying saved-valid C0 trials, the saved Gabor graphics have
Gain=0 and Offset=127: the orientation-dependent Gabor texture has zero gain.
Thus there is no visible orientation-dependent Gabor at C0.

## Unexpected additional physical visual difference

R4 fixation-marker size changes from0.15 to0.20 at original TS trial194,
TimeNow=170026 (17:00:26). The direct TS.Trial.FPSize agrees with both
TS.Trial.Graphics{6}.Size and Graphics{7}.Size (MATLAB one-based).
Graphics{7}.FrameBuffer=[8 14 10], so this change includes stimulus frame14.
All other decoded numeric graphics fields agree across the selected R4 C0
trials, apart from Condition/TrialNum metadata. R2 fixation size stays0.15.

| Run / nominal C0 group | Condition | Saved-valid n | Size0.15 n | Size0.20 n |
|---|---:|---:|---:|---:|
| R2 V0 | 2 | 12 | 12 | 0 |
| R2 V90 | 7 | 12 | 12 | 0 |
| R4 V0 T0 | 3 | 9 | 5 | 4 |
| R4 V90 T0 | 13 | 10 | 6 | 4 |
| R4 V0 T90 | 4 | 10 | 6 | 4 |
| R4 V90 T90 | 14 | 10 | 4 | 6 |

This is a run-time change shared across nominal labels, not a different
Gabor programmed for the two orientations. However, the underlying groups
have different physical fixation-size mixtures (especially T90:40% versus60%
large-marker trials). R4 also differs from the R2 all-small-marker baseline.
The condition table alone misses this per-trial physical change.
No causal explanation of the earlier C0 response discrepancy is established.

## Counts and requested corrected results

Candidate pool counts from saved-valid lists: R2=24, R4-T0=19, R4-T90=20.
These are eligible-list counts, NOT completed pools.
C0 congruency is undefined in the audit.

The requested pooled SNR/column/local/sensitivity/signed-projection modulations,
combined SNR interval, and reduction of nominal-label discrepancy were NOT
computed because the explicit physical-identity stop condition was reached.
Earlier separate-label results remain preserved and must not be presented as
pooled-C0 results. No alternate sorting/stratification was silently substituted.

## Runtime validation and artifacts

Read-only Python audit completed with assertions:
- Original DataTrial-slice -> iBLKTrial -> original TS trial identity and saved-valid lists PASS.
- All63 saved-valid C0 trials have zero Gabor gain/equal offset PASS.
- All3 condition-pair checks have only GaborOrt differing PASS.
- R4 physical fixation-size invariance FAIL, stop ENFORCED.
- Source TS SHA256 matches prior validated provenance; unchanged after audit.

Artifacts:
C:/Users/pt8363/.codex/visualizations/2026/10/03/01a1039d-e74e-7133-9bfb-73c23559d970/january-pooled-c0-audit/
- auditJanuaryC0Physical.py (reproducible read-only audit)
- januaryC0PhysicalAudit.json (all condition comparisons, source hashes, counts, stop/validation)
- januaryC0PhysicalTrialAudit.csv (63 trial rows with original slices/TS identities, sizes and zero-gain fields)
- JANUARY_C0_PHYSICAL_AUDIT.md (this review)

No DataTrial changes, pooling/bootstrap, fitting, N0-N3, calibration, projection,
decoder, architecture or legacy-neurometric changes. No MATLAB launched.
utils/getUsableTrials.m untouched. Milestone remains uncommitted; no push.
Stop for scientific review of the unexpected physical fixation-marker change.
