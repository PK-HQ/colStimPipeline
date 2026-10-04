# First January neural-constrained upstream fit

Status: SCIENTIFICALLY REVIEWED AND RUNTIME VALIDATED; numerical 4/4 and graphics 4/4 passed.
The user now explicitly authorizes N0/N1/N2/N3 fitting. Earlier handover
statements prohibiting fitting are superseded for this bounded milestone.
No commit or push.

## Scientifically reviewed and runtime-validated checkpoint — 2026-10-03

The user has accepted the January N0-N3 neural fit and graphics milestone.
Numerical tests: 4/4 passed; graphics regressions: 4/4 passed, R2023b Update11.
All five regenerated figures and the saved numerical results were reviewed.
The user explicitly authorizes a scoped local commit and descriptive tag;
no push. Earlier pending-runtime/no-commit statements below are historical.

| Model | gOpto1 | etaNorm | Gaussian quadratic Q |
| --- | ---: | ---: | ---: |
| N0 | 0.0592623443808462 | 6.13602184267936 | 14.2724105563689 |
| N1 | 0.0877547389967783 | 6.13602184267936 (frozen) | 11.4028276907105 |
| N2 | 0.0592623443808462 (frozen) | 0 | 13.8566197330897 |
| N3 | 0.0852156428344388 | 0 (lower bound) | 11.2199875213823 |

Nearly all improvement is attributable to gain. Freeing eta gives only
delta-Q=0.1828401693 beyond N1. etaNorm is weakly/unidentified across [0,10];
do not interpret the N3 boundary optimum as evidence that true normalization
is zero. Gain bounds remain [0,1.0436616252684185], with g2/g3 frozen.

N3 retains all eight empirical point-estimate signs but does not reproduce
empirical contrast amplification: all four predicted magnitude ratios are
0.8947-0.9404, versus empirical point ratios 1.8851-6.5713. It improves overall
amplitude but leaves structured contrast-dependent residuals. Three of four
low-contrast effect intervals cross zero; ratio significance is not the primary
basis for inference. A definitive architecture rejection is not established.

Saved eta profile changes Q by only ~0.315 from eta0 to eta10. The saved
profiles are approximate: at checkpoint eta, N1 improves on the stored profile
by 0.02243. This does not strengthen separate parameter identification.

Numeric source artifacts remain the original saved outputs:
C:/Users/pt8363/.codex/visualizations/2026/10/03/01a1039d-e74e-7133-9bfb-73c23559d970/january-neural-fit
- januaryNeuralFit.mat SHA256:
  A6F32180FFDCB4EE753EBE9A2796D81CB11F88991D9433A1254CAFDB62EAED6F
- januaryNeuralBootstrap.mat SHA256:
  87D5F230B5911B473AB691C953767FF5E9EF9FC43A8C5121600AD1ABC453004C
- januaryNeuralScientificReview.md contains the numerical review pack.

Commit scope: ten neural-fit/graphics MATLAB files, this review, and the
unchanged describeJanuaryPairs.m metrics helper required by runJanuaryNeuralFit.
Earlier uncommitted calibration implementation/review and unrelated changes
are excluded. .codex/HANDOVER.md and docs/REPO_MAP.md remain intentionally
ignored/local and are not force-added.

Next authorized diagnostic: target-aligned additive contrast modulation
s_target*(Delta40-Delta0), with s_T0=-1 and s_T90=+1, using existing draws.
Prespecified combined statistic: simple mean over the four pairs within
each saved bootstrap replicate. Do not resample, refit, add parameters,
change calibration/projection/bounds, or expand the architecture.


## Accepted input evidence

Existing calibrationValidation.txt reports 8/8 tests passed in MATLAB R2023b
Update 11. Executable calibration code remains untouched; no rerun required.

Frozen baseline-only calibration:
a = 0.00021244563475114026 dF/F
b = 0.028151331512432903 dF/F per raw model response unit
N=11 baseline conditions; baseline RMSE=0.000271775341,
LOCO held-out RMSE=0.000465431125.

N0 gOpto1=0.05926234438084618, etaNorm=6.136021842679357.
Frozen gOpto2=1.0436616252684185, gOpto3=9.904467801425964;
allowed gOpto1=[0,1.0436616252684185], etaNorm=[0,10].
These values were read from the saved calibration donor in the existing MAT
artifact, without a MATLAB launch. Main runtime independently verifies them
against the donor's full frozen parameter vector.

N0 held-out RMSE=0.000252611738, MAE=0.000187424758,
Pearson=0.819978941, Spearman=0.638600568, signs=8/8.
These are accepted prior N0 results, NOT new fit results.

| Visual / target | Empirical magnitude40/0 | N0 magnitude40/0 |
| --- | ---: | ---: |
| V0 / T0 | 1.88513853783442 | 0.730172399187106 |
| V0 / T90 | 2.6952023230302 | 0.990270516561440 |
| V90 / T0 | 2.53951745115546 | 0.990266364260149 |
| V90 / T90 | 6.57134964189414 | 0.730334146369997 |

Dominant prior discrepancy: magnitude grows at high contrast empirically,
whereas N0 attenuates or stays nearly constant. New fitting must test this
structure explicitly; high pooled correlation cannot establish success.

## Bootstrap and weighting

bootstrapJanuaryNeuralDeltas loads ONLY the exact saved January R2/R4
DataTrial paths, read-only. Saved TrialIndex.IsValid and saved condition/slice
positions supply validity; Outcome is not used. Masks, signs, reference maps,
registration and observation calibration remain fixed.

Every valid trial is passed through existing projectNeuralConditions.
The fixed signed projection is linear:
projection(mean(sampled maps)) = mean(projection(sampled maps)).
Each run/condition cache is checked against BOTH the projection of its mean
native map and the validated saved condition projection, tolerance 1e-12.
Thus each bootstrap recomputes the full empirical delta from sampled trial
means through the exact observation operator, using this exact linear
factorization instead of repeating pixel arithmetic 5000 times.
This shortcut would be invalid for a nonlinear or fitted observation operator.

Default 5000 replicates; local mt19937ar RandStream seed 4172603; no global
RNG modification. Each unique condition is sampled independently, with
replacement, retaining its original n. A shared R2 baseline is drawn once per
replicate and reused across paired targets, preserving eight-point covariance.
Save all draws, seed, RNG type, per-trial projections, original slices and TS
trials; percentile intervals use linear interpolation at 1+(B-1)*p.
No analytical SE approximation or recalibration.

The primary objective is selected ONCE before N0-N3:
- Full bootstrap covariance Gaussian quadratic r' C^-1 r, computed via lower
  Cholesky L and sum((L\r).^2), if covariance is positive definite, condition
  number <1e6, all split-half SE ratios in [0.8,1.25], split covariance relative
  Frobenius difference <0.25, |bootstrap skewness|<1 and |excess kurtosis|<2.
- Ordinary SSE for every model if any criterion fails.
No ridge regularization, diagonalization, SE clipping or silent objective switch.
Covariance is empirical across joint replicates, not an invented approximation.
The objective omits the constant log determinant shared across all models.
These checks concern numerical stability and rough Gaussian adequacy, not proof
of a likelihood model; uncertainty excludes calibration, drift and registration.

Ratio intervals are descriptive percentiles of absolute bootstrap ratios.
Flag any denominator effect whose CI contains zero: its ratio can be unstable.
Do not interpret such ratio intervals as precise amplification estimates.

## Exact model evaluator and bounds

makeJanuaryNeuralEvaluator uses buildPhaseV1Encoder and the existing
observePhaseV1Population at every nonzero-gain evaluated parameter pair.
No second encoder, forward equation, spatial mapping or decoder evaluation.
Duplicate zero-contrast inputs may share raw evaluations; all eight empirical
identities remain explicit. At g=0 the delta is identically zero for every eta.
N0 must reproduce accepted measured deltas within 1e-12.

DeltaMeasured = b*(ModelOpto-ModelBaseline); a cancels.
Reuse FIRST configured saved Columnar parameter donor, fComplex=0.7, cluster1.
Its donor label records provenance; decoder weights do not enter.

Allowed physical gOpto1:
[cfg.GOptoBounds(1), min(cfg.GOptoBounds(2), frozen gOpto2)]
Allowed etaNorm: buildUnifiedV1Params.etaNormBounds, currently [0,10].
Production cfg.GOptoBounds overrides generic encoder gOptoBounds as in
phaseV1FitJob. Intersecting with frozen gOpto2 preserves the historical
g1<=g2<=g3 scientific constraint. Do not silently release ordering.
Record saved g2/g3 and full frozen vector. No behavioral rescoring.

N0 uses unchanged saved g/eta. N1 varies only g; N2 only eta; N3 both.
The existing log1p(g) and linear eta coordinates, scaled to unit bounds,
are reused solely as optimizer coordinates. No scientific parameter added.
All reported parameter values/bounds are physical.

## Optimization and identifiability

Full-domain 25x25 initial grid plus exact N0 coordinates. N1/N2 use endpoint
and checkpoint candidates plus bounded fminbnd searches in all detected grid
basins. N3 uses checkpoint, N1/N2 optima, best grid point, four corners and
up to four grid local minima; fminsearch bounded penalty and explicit
projection safeguard, at most 600 evaluations per start.
Record every physical start/optimum, objective pair, exit flag, evaluations
and message; endpoint candidates have NaN optimizer flags with explicit status.

After N3 multistarts, add 13 samples per axis within two coarse-grid intervals
around its provisional optimum, retaining the entire broad-domain grid.
Refined profiles minimize over the other parameter in every detected basin
plus endpoints/warm candidates. Better profile solutions feed a final polish.
Assert nested fits do not worsen their parent objective.
Caching avoids identical repeated model evaluations.

Save full-domain/refined 2D surface with N0/N3 markers, and physical profile
tables. Numerical profiles/global search are substantial optimizer checks,
not a mathematical proof of a unique global optimum.

Descriptive near-optimal region:
Gaussian quadratic increment 5.991 as a conditional reference, explicitly
NOT a calibrated confidence region; otherwise within 5% of best SSE.
Report profile envelopes, their fractions of allowed optimizer-coordinate
widths, finite-difference weighted Jacobian singular values/condition and
absolute sensitivity-column cosine. Flag broad valley/ridge if either span
fraction >0.25, sensitivity condition >100, or cosine >0.99. Boundary optima
receive a one-sided constraint assessment. Compactness is conditional on
frozen measurement and the finite allowed domain; do not claim unconditional
separate parameter identification.

## Required runtime and review

ONE command in existing interactive MATLAB R2023b:

    addpath('Y:/users/PK/colStimPipeline/models/unifiedV1/neural');
    result = validateJanuaryNeuralFit('C:/Users/pt8363/.codex/visualizations/2026/10/03/01a1039d-e74e-7133-9bfb-73c23559d970/january-neural-fit');

Runs only four new tests, then this milestone. Accepted older suites are not
rerun. Tests cover known identifiable nested solution, boundary/ridge behavior,
Gaussian quadratic objective consistency, valid-only bootstrap, shared
baseline covariance, native-map linear projection identity and RNG repeatability.
Main runtime also asserts frozen calibration, exact identities, N0 reproduction
and nested objective ordering. No standalone MATLAB process is launched.

Inspect:
- januaryNeuralUncertainty.csv and januaryNeuralBootstrap.mat
- januaryNeuralFitMetrics.csv (SSE, RMSE, MAE, correlations, signs and objective)
- januaryNeuralFitPredictions.csv (32 rows, eight identities per model)
- januaryNeuralFitContrastRatios.csv (four groups per model)
- januaryNeuralFitStarts.csv and januaryNeuralProfileStarts.csv
- januaryNeuralGainProfile.csv / januaryNeuralEtaProfile.csv
- januaryNeuralFit.mat (full reproducible numerical result/surface)
- neuralFitValidation.txt / neuralFitRuntime.txt / januaryNeuralFitReport.txt
- januaryNeuralEffects.png (effects AND signed residuals)
- januaryNeuralObservedPredicted.png
- januaryNeuralContrastRatios.png
- januaryNeuralObjectiveSurface.png
- januaryNeuralProfiles.png

Do not choose a scientific outcome before actual runtime review.
Review four requested decision categories: architecture generates amplification;
improves with structured contrast residual; fails within allowed domain; or
answer ambiguous due to joint non-identifiability. A finite grid alone does
not prove impossibility across a continuous domain. Characterize residuals;
do not introduce new target gains, recruitment or normalization mechanisms.

R2023b mlint used without a MATLAB launch. Historical R2018b syntax/API reviewed
separately; no R2018b runtime claim. Native sources and existing code untouched.

## Plot-only recovery — 2026-10-03

The user's single R2023b milestone passed all four new numerical tests,
completed bootstrap/fitting/profiles and wrote the full numerical result and
CSV tables. Figure generation failed in plotJanuaryNeuralFit, original line84.
Accepted numerical execution is valid; do not rerun it.

Exact immediate cause: diff(x) returns one entry per grid interval.
max(diff(x)/12,.03) is an ELEMENTWISE maximum with .03, so dx remains a
vector. Concatenating left/right expressions produces many limits rather
than the required two. dy has the identical bug. The observed N3 etaNorm=0
is a valid lower-bound optimum, not evidence of an invalid numerical fit.

Independent axis-range issue: equal data extrema make scatter margin zero,
giving identical limits. A clipped local window can also collapse through
rounding, or reverse for a center outside its domain.

Graphics-only changes:
- plotJanuaryNeuralFit.m: replace scatter and zoom limit calculations.
- januaryNeuralPlotLimits.m: use scalar extrema/domain span, clip center to
  domain, return a 1x2 finite increasing row; use full domain if a narrow
  clipped window collapses; expand display only for a constant domain.
- tests/testJanuaryNeuralPlots.m: boundary/near-boundary, row/column grids,
  constant/empty/nonfinite/tiny ranges, and two complete five-figure fixtures.
  No neural evaluator, bootstrap or optimization called.
- regenerateJanuaryNeuralFigures.m: run ONLY these four graphics regressions,
  load saved result and render five PNGs. No saved MAT/CSV rewrite.

Audit of all xlim/ylim calls:
- Effects/residuals: fixed [.5 8.5] increasing limits, safe.
- Scatter: both xlim/ylim use the new padded-range helper.
- Ratios: fixed [.5 4.5] increasing limits, safe.
- Surface zoom: xlim/ylim use scalar clipped-domain helper.
- Profile xlim calls are getters of MATLAB's valid automatic limits, used
  only to draw the reference line; no computed limit setter.
- Full surface and other y axes remain MATLAB-managed.

The first save('januaryNeuralFit.mat','result','-v7.3') precedes every figure.
That 789732-byte file and all numerical CSVs exist. The final save adding
result.Figures and januaryNeuralFitReport.txt occur after plotting and were
not reached. Neither is needed for regeneration: the first MAT contains
all five figures' complete numerical inputs.

Preserved numeric MAT SHA256:
januaryNeuralFit.mat:
A6F32180FFDCB4EE753EBE9A2796D81CB11F88991D9433A1254CAFDB62EAED6F
januaryNeuralBootstrap.mat:
87D5F230B5911B473AB691C953767FF5E9EF9FC43A8C5121600AD1ABC453004C
Also verified unchanged hashes for bootstrapJanuaryNeuralDeltas,
fitJanuaryNestedModels, makeJanuaryNeuralEvaluator and runJanuaryNeuralFit.

In the same interactive session, run only:

    regenerateJanuaryNeuralFigures('C:/Users/pt8363/.codex/visualizations/2026/10/03/01a1039d-e74e-7133-9bfb-73c23559d970/january-neural-fit');

This writes plotRegenerationValidation.txt and regenerates the five PNGs.
Do not invoke validateJanuaryNeuralFit/runJanuaryNeuralFit again for this repair.
R2023b standalone mlint clean; new graphics runtime pending the above command.
No numerical code/calibration/parameter bounds/scientific values changed.

## Completed selective contrast-modulation diagnostic (2026-10-03)

See CONTRAST_MODULATION_REVIEW.md for the complete four-pair and combined results.
Scientific clarification supersedes any earlier unqualified "contrast amplification" wording:
the eight deltas are matched-baseline signed orientation-projection effects,
R(patterned opto + visual) - R(matched baseline + visual), at each matched orientation/contrast.
The diagnostic is contrast modulation of the signed orientation-selective opto effect.
Empirical point estimates are positive 4/4; N3 predictions are negative 4/4.
Individual bootstrap intervals all cross zero. The prespecified mean is 2.8962e-4 dF/F
(SE 1.1172e-4; percentile95 [0.6928e-4,5.0429e-4]; 4981/5000 draws >0).
N3 mean is -0.1523e-4 dF/F. Existing replicate covariance is preserved.
This is not total opto/neural amplification or evidence of superadditivity, and does not
by itself justify architecture expansion. A separate matched-baseline common-mode /
total-response analysis is required before claims about optogenetic subadditivity or
normalization; do not start it yet. Stop for scientific review.
Prior validated milestone checkpoint: 027f52e7400d5996faa9209965e8929aed9cf2c1,
tag unifiedV1Phase-neural-constrained-fit. Diagnostic scientifically reviewed on 2026-10-04; separate local checkpoint tag unifiedV1Phase-signed-contrast-modulation. No push.
