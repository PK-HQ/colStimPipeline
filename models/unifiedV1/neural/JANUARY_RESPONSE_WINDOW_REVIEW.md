# January response-window review — validated authoritative definition

The user's timing clarification resolves the earlier stop. Proceed with pooled
C0 analysis using unchanged native maps and all canonical saved-valid trials.

## Validated analysis definition

The authoritative definition is gaStabIntegrate.m response frames4:10 inclusive,
normalization/anchor frames1:3. Both JanuaryR2/R4 StabIntgS004E010 products
store these exact indices, with DAVersion4.2.10, FrameRate20Hz, and saved
FrameDuration50.00199890136719ms. No frame selection, integration, spatial
filtering, calibration or trial validity was changed.

| MATLAB frame | Nominal label relative to trial/fixation reference (ms) |
|---:|---:|
| 4 | 200 |
| 5 | 250 |
| 6 | 300 |
| 7 | 350 |
| 8 | 400 |
| 9 | 450 |
| 10 | 500 |

Producer:
\\172.17.49.6\data\users\PK\GeneralDataAnalyses\Current\gaStabIntegrate.m
Lines241-243 calculate
DataTrial=(mean(stabilizedTrial(:,:,4:10),3)-mean(stabilizedTrial(:,:,1:3),3))
          /mean(stabilizedTrial(:,:,1:3),3).
Lines339-341 save the indices. The response is the arithmetic average of the
seven saved samples, with nominal labels200-500ms. Multiplying by the saved
floating frame duration gives200.007996-500.019989ms; this tiny precision
difference does not select a different frame set.

## Task interpretation

User-authoritative behavioral visual onset is150ms after fixation/trial-start.
The intended interpretation is a response window beginning approximately50ms
after onset, with nominal response samples spanning50-350ms after onset.

## Unresolved but nonblocking clock-reference provenance

Acquisition TS records DurationPreTOn120ms and
TimeStimStart-TimeOITrigger120ms. The imaging trigger has NOT been established
as identical to behavioral fixation/trial-start zero. This clock-reference
offset remains unresolved; it does not invalidate the user-authoritative
frames4:10 analysis definition and does not block pooled C0 inference.
No temporal realignment or reintegration was introduced.

## Irrelevant to integrated-map timing

saTimeCourseROI.m lines92-99 sets DelayOI20ms for AllegroClient and line237
uses k*FrameDuration-DelayOI for display. This is a legacy plotting convention.
gaStabIntegrate.m does not apply that display offset. Do not subtract20ms from
the integrated maps or change the selected frames because of that display.

## Trial selection

Fixation-marker size is explicitly irrelevant. Do not filter, stratify,
partition, rebalance target counts, or perform a pre/post marker analysis.
Use saved iValidBLKCond/iValidBLKTrialCond and the validated physical mapping.
utils/getUsableTrials.m remains untouched.
C0 Gabor Gain=0,Offset=127 is verified; nominal orientation is metadata only.
Pooled saved-valid counts: R2=24, R4-T0=19, R4-T90=20; unequal Ns retained.
C0 congruency is undefined.

Read-only timing audit established the stored indices, source hashes and event
times. The previous audit JSON is historical evidence, with its stop status
superseded by this explicit user decision. Current pooled-C0 numbers and runtime
evidence are in POOLED_C0_REVIEW.md.
