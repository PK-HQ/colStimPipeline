# Frozen upstream pooled-C0 diagnostic — validated Case B

MATLAB R2023b Update11 runtime validated by the user: 4/4 focused tests passed,
zero signed-prediction reproduction error for all8conditions in all4states.
All N0/N1/N2/N3 are CaseB in each of the4conditions and the combined mean.
This is a qualitative readout comparison, with no fitted net measurement model.

## Validated frozen results
Model | gOpto1 | etaNorm | Combined net (model units) | Combined signed (raw) | Combined signed (existing calibration)
N0 | .0592623443808462 | 6.13602184267936 | -.000194740130797544 | -.000625679621755460 | -.0000176137144526116
N1 | .0877547389967783 | 6.13602184267936 | -.000286233378118100 | -.000912236632687734 | -.0000256806758645779
N2 | .0592623443808462 | 0 | -.0000313581863715430 | -.000376298236458573 | -.0000105932964020892
N3 | .0852156428344388 | 0 | -.0000450911626546589 | -.000541093951855842 | -.0000152325152180662

Empirical SNR net negative4/4; mean-.006025639888 dF/F,
95%CI[-.011474286789,-.000506534883].
Empirical target-aligned signed positive4/4; mean+.000287898374,
95%CI[+.000067424661,+.000503868701]. Individual signed CIs all cross0.
V90/T0 target-minus-opponent remains secondary, not a general rule.
Model net has no empirical dF/F calibration: compare sign and relative contrast
dependence only, never equate the raw model net and empirical SNR magnitudes.

## Observable prespecified before evaluation
Net=mean(observePhaseV1Population state.Population(:)).
Uniform full support: 101x101positions, four SF[1 2 4 8], twelve orientation
channels0:15:165. Axes -1:.02:1deg / -4:.08:4mm. No camera512x512 mapping, ROI,
ellipse readout restriction, decoder envelope or feature selection.
Existing SF weights remain in RFs/normalization; no extra readout weights.
Frozen complex fraction .7; simple fraction .3 averages phases[0 90 180 270].
Existing fixed simpleScale retained. Complex squared quadrature magnitude;
simple rectified quadrature. Shared denominator makes class/phase averaging exact.
The post-normalization observer retains [y,x,SF,orientation]; class/phase are
already marginalized. No post-normalization net field previously existed.
Encoder WholePopulationMean diagnostics are pre-normalization. Behavioral cache
contains decoder weights and cannot serve as a population-total observable.
The uniform mean is supported by the encoder's full-grid mean/unit-total class
mass conventions. Sum differs by the fixed constant489648.

Trace: buildUnifiedV1Params -> makeV1RFs -> computeV1Energy ->
buildPhaseV1Encoder / computeNormalization -> observePhaseV1Population.
buildPhaseV1Cache / predictPhaseV1 not invoked.
One physical no-pattern C0 baseline, plus V0/C40 and V90/C40 baselines.
One physical patterned C0 state for each target; T0/T90 never pooled.
Matched delta=patterned-minus-no-pattern; modulation=C40-minus-C0(target).
Signed=preferred90-minus-preferred0, T0 aligned by-1, T90 by+1.
Net never sign aligned. Existing positive affine slope applies only to signed,
and reproduces every saved prediction exactly. No new calibration or net slope.
No fitting, bootstrap, surfaces, decoder changes, recruitment or architecture changes.

## Analytic cross-check of net
X=f*C*a^2+(1-f)*mean(S,phase)*a; V=f*QC*a^2+(1-f)*QS*a;
O=g*drive; P=eta*g*drivePool; G=G50; all X,V,O,P nonnegative, G positive.
C40-minus-C0 matched modulation at each feature is exactly:
-O*V/((V+P+G)*(P+G))-X*P/((V+G)*(V+P+G)).
Thus net modulation is nonpositive pointwise and strictly negative for the
positive frozen gains and overlapping supports. At eta0, target-aligned raw
signed modulation=12*net modulation.
This net proof does NOT establish the signed sign over the parameter domain:
signed modulation subtracts opponent-channel modulation from target-channel
modulation. The existing signed mismatch must be tested separately.
Net attenuation even at eta0 does not identify eta or establish a specific
optogenetic-normalization mechanism. Prior weak eta identifiability unchanged.

## Reconciled package
Directory: outputs/unifiedV1Phase/frozen-upstream-pooled-c0/
Authoritative:
januaryFrozenUpstream.mat
januaryFrozenUpstreamEffects.csv
januaryFrozenUpstreamComparison.csv
januaryFrozenUpstreamCombined.csv
validation.json
januaryFrozenUpstreamAnalyticChecks.csv (all20rows now copied from validated runtime)
analyticValidation.json (updated status/source SHA256)
reconcileJanuaryFrozenUpstream.py and reviewJanuaryFrozenUpstreamAnalytic.py regenerate
the reconciled CSV with no scientific recalculation.
Original pre-runtime artifacts/review preserved under pre-runtime/ and explicitly
SUPERSEDED. Obsolete NaNs/pending statements there are historical, not current.
Runtime MATLAB MAT/CSV input files unchanged by reconciliation.

## Checkpoint and next task
This validated diagnostic is authorized for a dedicated local checkpoint/tag:
unifiedV1Phase-frozen-upstream-case-b. No push. Unrelated changes excluded.
Next milestone: existing-architecture feasibility sweep of the SAME validated
gOpto1/etaNorm bounds, no fit, deterministic dense grid, empirical magnitudes
unused. New milestone UNCOMMITTED until numerical/scientific review.
