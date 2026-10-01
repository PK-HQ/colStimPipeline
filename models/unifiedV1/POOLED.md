# Power-cluster Merged analysis

Run in the configured MATLAB session from the repository:

```matlab
clear functions
addpath(fullfile(pwd,'models','unifiedV1'))
result = runUnifiedV1PowerClusters;
```

This entry point fits experimental power clusters 1, 2 and 3 only. It does not
call the individual-session fitter, Bill preparation or Psycluster fitting.
The original `runUnifiedV1Chamber` entry point remains unchanged.

## Observations and benchmark

The default source is `Chip/Meta/summary/statisticsL-final43.mat`; only its
`mdlStruct` variable is loaded. The saved aggregate record is selected by both
`clusterID` and `columnTargetGroup='experimental'`. Its model rows and blocks
must match the finalized labels, experimental mask, control exclusion and
`clusterBlocksIdx`. Missing fields or inconsistent mapping fail explicitly.

The target is `LweibullfreeAllC1.xBlock/yBlock`, first three conditions, before
5-point binning. Historical within-session Horizontal/Vertical averaging is
preserved. Each finite native pair retains its model-row identifier. Counts
are reconstructed independently: n=20, n=40 when x is within the existing
`sqrt(eps)*max(1,max(x))` zero tolerance, k=clip(round(y*n/100),0,n).
The score is **Merged nominal-count NLL**, not a raw-trial likelihood.
Identical contrast values share prediction evaluation only; every observation
still contributes its own reconstructed k/n term. No interpolation is used.

Saved Weibull condition parameters are evaluated directly at these contrasts
and rescored using the same `unifiedV1Likelihood` probability clipping,
`[1e-10,1-1e-10]`, and omitted combinatorial constant. This is labeled
**saved Weibull rescored on native Merged contrasts**. The legacy binned NLL is
retained separately. Rescoring does not claim an unbinned Weibull maximum.
Saved aggregate points/SEM are used for display and audited against the native
count reconstruction; the display bins never enter the unified objective.

## Model and fits

Encoder, normalization, opto mechanism and both decoder definitions are reused
unchanged. `visualGain` multiplies contrast before exact quadratic scaling of
the cached visual energy and normalization pools. RFs, convolution, unit opto
drive/pool and visual-only decoder weights are constructed once. Optimization
and final prediction use the full 101 x 101 spatial grid. No Monte Carlo is used.
Both hypotheses receive the same nominal 20-column, unit-power opto template;
gOpto represents effective neural drive, not a calibrated power-to-activity map.
Delivered power metadata are reported in mW alongside gOpto.

Each decoder is fitted independently with the same deterministic multistart
simplex procedure. Bounds: visualGain [0.1,10], sigma [0.02,5], gOpto [0,100],
etaNorm [0,10]. The gain bound is an explicit modeling choice configurable via
`VisualGainBounds`; the other bounds are inherited from the existing model.
Coordinates use log(gain), log(sigma), log1p(gOpto) and linear etaNorm, scaled
to [0,1]. Out-of-bound simplex proposals receive a penalty without evaluation.

Canonical saved experimental Ptotal min/median/max establish the cluster order.
Only when medians increase and adjacent ranges do not overlap are the three
bounded drive coordinates sorted during decoding. This enforces
gOpto1 <= gOpto2 <= gOpto3 without extra parameters; equal drives are allowed.
Otherwise ordering is not imposed. Ordering activity and ordinary bound hits
(within 1% of the transformed bound interval) are reported separately.

A, the primary constrained result: calibrate gain and sigma with baseline
alone for each cluster, freeze all six, and optimize three drives plus shared
etaNorm using opto observations. B, the diagnostic: optimize all ten parameters
against all three conditions, seeded with A. A remains an incumbent candidate,
so B cannot have a worse total objective. The total number of estimated
parameters is ten in either case, although A's final stage has four free.

The joint diagnostic flags a gain/noise change outside a factor of 1.25 or a
total NLL improvement >10. These configurable thresholds are descriptive,
not significance tests. A remains primary regardless of B's score. Evaluation
budgets are bounded; exit flags/restarts are retained and nonconvergence must
not be interpreted as proof of a maximum or a decoder winner.

## Outputs and checks

A fresh `outputs/unifiedV1/Chip-L-pooled-<timestamp>` contains preparation,
incremental fit and completed-fit checkpoints before summary/figure packaging;
`results.mat`; `cluster-parameters.csv`; and `fit-comparison.csv`. Numerical
outputs include all requested per-condition scores, parameters, native Weibull
comparisons, power ranges, bound hits, diagnostic shifts and convergence.
Default results are compact; `SaveFullPopulation=true` optionally retains the
encoder. Caches are never retained in saved results.

Four figures are exported as PNG and vector PDF: architecture; actual pooled
encoder/decoder maps; cluster-2 mechanisms plus fitted drive across clusters;
and the 3 x 3 behavioral comparison using primary constrained fits. The
mechanism uses mean correct-signed DV across the two visual orientations;
choice probabilities are the mean of their Gaussian CDFs, not the CDF of that
mean DV. Spatial pooling changes visualization only. Full parameter shifts,
native predictions/DVs, residuals and normalization means are in results.mat.

The loader checks selection, reconstructs the saved display counts, and rejects
invalid references before encoder construction. The existing encoder sanity
checks run before fitting. Completed code/static checks do not establish
scientific validity; inspect optimizer convergence and rendered results.
