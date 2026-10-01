# Phase-aware power-cluster model

This is a separate scientific version. The phase-invariant
`runUnifiedV1PowerClusters` retains its separate scientific implementation and outputs.
No phase production grid is launched by development/static checks.

## Entry points

From the repository in the configured MATLAB session:

```matlab
clear functions
addpath(fullfile(pwd,'models','unifiedV1'))
cfg = phaseV1Config('smoke');
result = runUnifiedV1PowerClustersPhase(cfg);
```

Shared paths are platform-aware: DataRoot defaults to the Windows UNC shared
root on Windows and `/eslab/data` on Unix/Uranus. ModelFile is constructed as
`fullfile(cfg.DataRoot,'Chip','Meta','summary','statisticsL-final43.mat')`.
Use constructor overrides to build paths from a custom mount:

```matlab
cfg = phaseV1Config('smoke',struct('DataRoot','/eslab/data'));
% An explicit ModelFile takes precedence over the root-derived default:
cfg.ModelFile = fullfile(cfg.DataRoot,'Chip','Meta','summary','statisticsL-final43.mat');
```

The runner also accepts a partial options struct containing DataRoot and/or
ModelFile. Supplied values are preserved, including both fields in a fully
populated config. When changing DataRoot on an existing config, rebuild via
the constructor above or update ModelFile too: an existing ModelFile is an
explicit file choice and is never silently rewritten. Fresh configs should be
constructed on the destination platform. Repository paths use mfilename and
fullfile; output directories, filenames and scientific settings are unchanged.

The smoke preset uses fComplex=0.70, Columnar, Feature-SF and Feature-SF+Phase, one restart,
all three experimental clusters, full 101 x 101 pixels, and short optimization
budgets (40 baseline / 60 opto function evaluations per stage). It exercises
the real model, not a reduced-resolution surrogate. Budget exhaustion is
reported and is not evidence of convergence.

Self-tests without the smoke optimizers:

```matlab
cfg = phaseV1Config('smoke');
cfg.RunFits = false;
result = runUnifiedV1PowerClustersPhase(cfg);
```

For a separately authorized R2025b server run:

```matlab
cfg = phaseV1Config('production');
cfg.NumWorkers = 4;
% DataRoot defaults to /eslab/data on Uranus; no Windows-path edit is needed.
result = runUnifiedV1PowerClustersPhase(cfg);
```

Production defaults: fComplex=[0.50 0.70 0.80 1.00], three restarts, process
workers, baseline budget 1000 per cluster in each shared calibration and opto
budget 4000 per restart. Primary biological
setting: 0.70. The value 1.00 is a deliberately phase-invariant boundary control.
The three primary readouts produce 3 x 4 = 12 shared baseline calibrations,
followed by 3 x 4 x 3 = 36 opto jobs. Each calibration contains the three
clusters' six gain/noise parameters. Smoke uses three calibrations and three
opto jobs, each covering all three power clusters.
The optional joint diagnostic is off (`RunJointDiagnostic=false`).

## Behavioral target and metadata

`loadPhaseV1Clusters` reads selected variables from the final Psycluster MAT:
mdlStruct, bitmapData and behavioralData. It never reads a Bill chamber MAT.
Records are selected by clusterID 1/2/3 and columnTargetGroup='experimental',
and checked against finalized labels, control exclusion, model-row indices,
source blocks and block-indexed cluster assignments.

Each record's merged.baseline/con/incon supplies the exact saved x, successes
and nTrials used by fitAggregateView. These are the historical
**5%-contrast-binned Merged nominal counts**; they are not measured raw trial
totals. The plotted PC is exactly 100*k/n on the fitted bins.
The likelihood omits the binomial coefficient and clips probabilities to
[1e-10,1-1e-10] through the existing unifiedV1Likelihood.

The saved aggregate Weibull [A B alpha beta] is evaluated with
p=B+(1-exp(-(x/alpha)^beta))*(1-A-B). The loader asserts that the total
reproduces saved F.nLL within 1e-8*max(1,abs(F.nLL)), before encoder/fitting.
This saved binned F.nLL is the primary comparison. No Weibull is refitted.

Native-Merged robustness is optional (`NativeRobustness=true`). It rescores
these fitted phase parameters against the previous native observations; it
does not replace the primary historical-bin fit. The original native-Merged
runner remains independently available.

Per-block columns and power use computePowerMetricsFromSource, including
bitmapData.nColumns and PDDMD*AreaON*tDC. The existing stored-Ptotal fallback
is explicitly warned and recorded if needed. Cluster summaries compute actual
block means, sample SDs and min/max for columns, Ptotal, and each block's
Ptotal/columns (not a ratio of group means). Increasing non-overlapping measured
Ptotal ranges are asserted. Mean power is metadata only, never a factor in the
neural drive or an explanatory covariate.

Saved behavioralData.visualStim fields provide available experimental Gabor
size, x/y position, SF and phase ranges. Missing metadata are explicitly
reported. The reference model only defines a centered canonical visual grid;
absolute retinal position has no calibrated registration to that cortical
grid, and GaborSize has no verified conversion to the canonical Gaussian sigma.
Therefore this version retains that canonical geometry, preserves the source
metadata and adds no spatial fit parameters.

## Encoder and population mass

The original 12 orientations, SF=[1 2 4 8] cpd, DC-removed quadrature Gabor RFs,
101 x 101 grid, zero-padded convolution and centered Gaussian visual envelope
are retained. RFs and both visual orientations are computed once. Visual
contrast scales the linear response exactly; energy scales contrast squared.

For complex response q=Rcos+i*Rsin:
- complex cells: abs(q)^2;
- simple RF phase phi: max(Rcos*cos(phi)-Rsin*sin(phi),0), at phases
  0, 90, 180 and 270 degrees.

These classes are parallel. The simple response is not squared or collapsed
into quadrature energy. A single fixed scale factor matches the mean
100%-contrast response across all simple phases and both task orientations to
the complex mean, before applying population fractions. Specifically, use the
centered canonical 2-cpd, phase-0 Gabor at orientations 0 and 90, weight the two
orientations equally, and average each class over the entire 101 x 101 x 4 SF x
12 orientation grid (also averaging four phases for simple cells). Keep complex
scale=1 and set simpleScale=meanComplex/meanUnscaledSimple. Multiply every simple
visual response by this one positive finite constant before normalization-pool
construction. The saved responseScaling includes both unscaled means, the scale,
reference contrast/SF/phase/orientations and the averaging convention. The scale
has no fComplex input, uses no behavior, and is never optimized. Matching is at
this fixed reference only; linear versus quadratic contrast dependence remains.
This puts their
normalization contributions in common reference response units without adding
a fitted exponent or gain.

Before fitting, canonical-response-scaling.csv and responseScalingTable report
V0 and V90 separately for unscaled simple, complex and scaled simple responses.
Matched means the 2-cpd channel at the stimulus orientation, phase 0 for simple.
MatchedPeak is its maximum over space; MatchedIntegralMM2 is its spatial sum
times mmPerPixel^2 (response units times mm^2). WholePopulationMean averages all
spatial/SF/orientation bins, plus all four phases for simple. All are before
divisive normalization, population fractions or decoder weighting. Matching
whole-population means does not imply matching peaks or matched-channel integrals.

For N spatial/SF/orientation bins, complex mass per bin is fComplex/N and
simple mass per bin/phase is (1-fComplex)/(4*N). Thus total complex mass is
fComplex and total simple mass is 1-fComplex. Normalization is the existing
linear SF/orientation/spatial pool of the class-fraction-weighted activity
density. Four phase bins do not create four times the simple population.

## Explicit opto patterns and pairings

Each target orientation has 35 deterministic candidate centers in the same
5 mm x 4 mm ellipse. For k=1..5 and j=0..6 define
r=sqrt((k-0.5)/5), theta=2*pi*j/7+pi/14, and T0 candidates
(x,y)=(2.5*r*cos(theta), 2*r*sin(theta)) mm. These are five equal-area radial
strata with seven angles each. T90 reflects y -> -y, interdigitating its angular
lattice with T0 by half a sector without sharing any centers. Rank T0 candidates
by physical x^2+y^2 and keep the nearest 20; T90 uses the same reflected indices.
Thus selected physical radii match exactly, both selected sets are more central
than their full fields, and the two spatial masks remain distinct. The same
geometry is reused for every power cluster and fComplex.

Each selected center contributes a Gaussian column footprint with the existing
sigma=2.5 pixels=0.20 mm. The summed mask is clipped
to the ellipse and scaled to twenty single-column equivalent integrated
masses. The source locations and mask are fixed, not fitted and not an
experimental DMD reconstruction. Neither template uses the visual Gaussian
envelope or expression/illumination heterogeneity.

T0 activates preferred orientation 0; T90 activates 90. Each drives all SF,
all four simple phases, and the complex class. Its per-neuron drive uses the
existing G50 reference units, common to the already calibrated response classes;
the visual-only simpleScale is not applied a second time to opto. Define
**gOpto = fitted effective optogenetic drive of the unit 20-column pattern**.
It is neither mW nor measured neural activity. Twenty simulated columns are
used at every power level, regardless of small experimental count deviations.

The predictor evaluates:
- V0+T0 and V90+T90 for Con-Opto;
- V0+T90 and V90+T0 for Incon-Opto;
- V0 and V90 without opto for baseline.

V0 DV is negated for correct-signed evidence, V90 DV is positive-signed.
Each gets its own Gaussian CDF, then PC is averaged equally, preserving the
historical orientation-to-Merged convention. No final prediction assumes the
two orientations are symmetric.

## Decoder definitions and scaling

All three primary readouts multiply their feature weights by the same centered,
peak-one task-Gabor envelope, exp(-(xDeg^2+yDeg^2)/(2*stimulusSigmaDegrees^2)).
It reuses computeV1Energy's Gaussian width: sigma=1/3 degree=16.667 pixels=
1.333 mm under the existing coordinate conversion. The map is fixed before
fitting, independent of SF, phase, response class, fComplex and cluster, and
adds no free parameter. It replaces the previous ones(101) spatial factor.
Columnar's orientation factor remains -cos(2*preferredOrientation), identical
across SF, simple phase and response class. All primary decoders now use this
exact same orientation factor, including intermediate orientation channels,
with V0 negative and V90 positive. Their nonzero per-neuron weight scale is
identical; the common spatial factor peaks at one and there is no fitted or
decoder-specific weight multiplier.

The legacy Yuzhi optimal decoder is a visual-response difference over space,
SF and orientation, not a separable Gaussian spatial map. The common envelope
here explicitly reuses the existing visual-task Gaussian, not the legacy
single-column narrow decoder (SigmaNarrow=2.5 pixels) or its full matched filter.
Opto footprints and the full normalization pool never receive decoder spatial
weights. Peripheral opto neurons therefore retain their normal pool contribution
even where direct readout is weak.

Feature-SF (`FeatureSF`) is exactly Columnar multiplied by the SF=2-cpd mask,
for both response classes and every simple phase. Feature-SF+Phase
(`FeatureSFPhase`) further zeros simple phases 90/180/270, leaving phase 0 and
the identical complex 2-cpd tensor. Shared nonzero entries have identical
values: no additional orientation restriction or independent calibration is
allowed. Masked neurons still contribute normally to normalization. At
fComplex=1 the two feature hypotheses coincide by construction.

Primary weights, cached numerators and opto projections are never divided by
canonical visual DV. Decoder-specific baseline sigmaRel calibrates behavioral
sensitivity via sigmaRaw = sigmaRel * abs(canonicalVisualDV). This fixed reference
is the mean
correct-signed post-normalization DV for 100%-contrast V0/V90, visualGain=1,
gOpto=0, with that cache's population fractions. The analytical common
weight/sigma scaling-invariance test remains; the obsolete automatic decoder
rescaling and its baseline-noise refitting test have been removed.

`IncludeMatchedFilterControl=true` adds the optional VisualMatchedFilter
control. It reuses buildFeatureDecoder for complex visual-difference weights
and uses visual-only response differences for simple phases. At fComplex=1 its
complex readout retains the legacy helper's own calibration convention. This
optional control is not part of the nested primary family. It is never labeled as
either primary feature hypothesis. It is excluded from the default 36-job grid.

## Exact cache reduction and computation

With retained PowerN=1, all classes share one denominator. The weighted sum of
their normalized responses can therefore be evaluated exactly as:

```text
DV = sum[(C_weighted*a^2 + S_weighted*a + gOpto*T_weighted)
         / (Qcomplex*a^2 + Qsimple*a + etaNorm*gOpto*Qopto + G50)]
a = visualGain * contrast / 100
```

The coefficients already contain fractions, phase weights, frozen decoder
weights and fixed visual response-class scaling. No class tensors, RFs or convolutions are
rebuilt inside objectives. All features contribute to the precomputed
normalization pools before restricting evaluation to nonzero readout support.
The two feature readouts can omit most numerator locations exactly, not approximately.
The original spatial resolution is retained for all three hypotheses.
Temporaries contain at most four contrasts. Gaussian probabilities are analytic.

The pre-fit audit reports base/cache MiB, estimated cache replication with the
requested workers, and a timed 21-contrast forward call for each hypothesis.
This is a benchmark, not a guarantee about production runtime. Worker-process
MATLAB overhead is explicitly excluded from the memory estimate.

The unit perturbation diagnostic is independent of fitted gOpto. It reports
mass-weighted decoder projections of pre-normalization T0/T90 and the mean
normalization-pool contribution. These have different units and are reported
separately rather than silently put on one common quantitative scale.
The CSV covers all configured fractions/readouts. The pre-fit geometry/forward
figure shows all three primary readouts at the primary fraction with the same
encoder, unit perturbations, population fractions and full normalization pool.
It reports raw signed projections, the positive canonical visual DV, and
raw projection/canonical visual DV. The latter is a diagnostic ratio of a
pre-normalization opto numerator projection to normal visual evidence, not a
rescaled decoder or a simulated opto PC. Tables report measured absolute-
magnitude ranks within each fraction's three primary readouts (rank 1 largest;
exact ties share rank), for both targets and both raw/relative projections.
No ordering or distinctness is enforced by assertions. No behavior fit or
refitted gOpto is used. The pool must be identical across readouts.

## Fits, parallelism and checkpointing

Baseline calibration runs once per decoder x fComplex, independently of opto
restart count/seed. For each cluster it screens the original initial point
plus a fixed 3 x 3 grid at normalized gain/noise coordinates [0.1 0.5 0.9].
The best finite baseline-only likelihood initializes one existing local
fminsearch with the unchanged baseline budget, transformations, bounds and
incumbent safeguard. This deterministic screening adds ten objective calls
per cluster outside fminsearch; it does not increase MaxIter or MaxFunEvals.
It improves initialization but is not a proof of a global optimum.

The resulting six visualGain/sigmaRel values and normalized coordinates are
checkpointed and then reused identically by every opto restart of that cache.
Each opto job fits only three gOpto values plus shared etaNorm from opto counts.
Random restart perturbations affect coordinates 7:10 only; the original random
draw sequence for those coordinates is retained. Exact equality of frozen
baseline parameters is asserted before/after opto fitting and across jobs.
All three hypotheses use the same
bounds, deterministic restart seeds, optimizer and aggregate observations.
Sorted bounded log1p drive coordinates enforce gOpto1<=gOpto2<=gOpto3. Equality
is allowed and activity of this ordering constraint is reported.

Phase bounds are SigmaRelBounds [0.01,100], GOptoBounds [0,1000],
VisualGainBounds [0.01,10]; etaNorm remains [0,10].
Normalized coordinates use log gain/sigmaRel,
log1p drive and linear etaNorm. A bounded-penalty serial fminsearch is used.
Bound hits mean within 1% of a transformed bound. Exit flags and baseline
convergence are retained, including smoke budget exhaustion.
Both MaxIter and MaxFunEvals equal the configured stage budget: smoke baseline
40 per cluster and opto 60; production baseline 1000 per cluster and opto 4000.
Optional joint budgets are 1000 (smoke) and 10000 (production); joint fitting
remains off by default. TolX=TolFun=1e-5 in both presets. Production previously
used only 200/500; increased limits permit longer convergence but do not prove
it. Exitflag 0 remains unconverged. The wrapper also evaluates each stage's
initial and returned points outside fminsearch (two extra objective calls).
SigmaRel is the dimensionless fitted noise parameter, with identical bounds
for every decoder. The predictor still uses raw sigma in its unchanged Gaussian
choice equation. The reference canonicalVisualDV is computed before fitting at
visualGain=1 and gOpto=0; it never depends on fitted gain or noise. Decoder tensors
remain strictly nested and unscaled. The prefit test checks equal noise/reference
ratios and canonical signal/noise across all three decoders, including bound values.
Tables report SigmaRel, derived SigmaRaw, CanonicalVisualDV and SigmaRelBound;
raw noise has no independent bound flag. Bound proximity uses the same 1% rule.
Checkpoints use noiseParameterization='sigmaRel-v1', name coordinates 4:6
sigmaRel1:3, and save both sigmaRel and sigmaRaw. Baseline reuse, table generation
and plotting reject stale raw-sigma checkpoints explicitly; no old checkpoint
is silently reinterpreted. Joint diagnostic checkpoints use the same convention.

Production-budget pilot only (three shared calibrations, three opto jobs):

```matlab
clear functions
addpath(fullfile(pwd,'models','unifiedV1'))
cfg = phaseV1Config('production');
cfg.FComplex = .70;
cfg.NumRestarts = 1;
result = runUnifiedV1PowerClustersPhase(cfg);
```

Caller fields override presets and are asserted unchanged after configuration
resolution. FComplex is retained exactly as supplied; cache iteration accepts
either a row or column vector. PrimaryFComplex selects primary reporting and
does not reduce the fitted fraction grid. The runner prints its source path,
the resolved configuration-function path, effective fractions, primary fraction,
restart count, requested/actual workers, and expected baseline/opto counts.
Requested configuration and dispatch metadata are saved alongside result.config.
With three primary decoders, four fractions and three restarts, the run requires
12 shared baseline calibrations and 36 opto jobs. Assertions verify every
decoder/fraction cache and every restart, including optional-control counts.

UseParallel reuses an existing pool only when its worker count equals NumWorkers.
A mismatched pool is explicitly reported, deleted and recreated with
parpool('Processes',NumWorkers); failure to obtain the exact count stops the run.
Pool setup and actual-worker reporting occur before data loading/encoder work.
No pool is started for RunFits=false or UseParallel=false (actual workers=0).
A parallel.pool.Constant broadcasts fixed caches once per worker. There are
two sequential coarse parfor stages: first the unique baseline calibrations,
then the opto jobs after all finite calibrations have been checked/checkpointed.
The same cache constant is reused; there is no optimizer-internal or nested parallelism. Existing
thread pools with the requested count are reused and their class is printed; process pools are preferred
for a first server validation.

Each job saves decoder, fraction, restart, seed, named parameter order, scores,
exit flags, bounds, time and errors to its own checkpoint. A temporary file is
renamed after saving to avoid replacing a completed checkpoint with a partial
write. Shared files are named baseline-<decoder>-f<percent>.mat (restart=0)
and are saved after each baseline cluster and at completion. The aggregate
baseline-calibrations.mat and result.baselines retain every shared result.
Opto checkpoints link baselineCheckpoint and copy the frozen baselineParameters,
baselineUnit, bounds and exit flags. Opto evaluations count only that job's
search; baselineEvaluations records the shared work separately. Baseline
screen evaluations are also recorded separately in the calibration result.
Opto checkpoint naming remains restart-<decoder>-f<percent>-r<restart>.mat.
Failed/nonfinite calibrations block opto dispatch. Finite exitflag-0 baselines
are explicitly warned and retain their flags; they are not called converged.
Completed restart files remain independently readable after interruption;
this version does not automatically resume or trust an earlier run's files.
prepared.mat is only written, never loaded by the runner. Each invocation creates
a fresh timestamped output directory; a prior .70 pilot cannot restore its
configuration into a new run. If observed fractions differ from the caller,
check the printed source paths and requestedConfig rather than assuming resume.
The best finite completed total NLL is selected for each decoder/fraction.
Joint diagnostics are optional and include the constrained fit as an incumbent.
They retain their existing separate refitting semantics when explicitly enabled;
they never replace the shared baseline in the primary constrained opto result.

## Targeted opto rescue / continuation

runPhaseV1Rescue loads a production results.mat or completed-restarts.mat
(or the containing directory). It uses saved aggregate observations, saved
configuration and each target's own shared baseline. It never reloads animal
data, recalibrates baseline, or launches the production grid. Raw-sigma
checkpoints are rejected. Each target's original NLL must reproduce with the
current encoder before that target is fitted.

```matlab
clear functions
addpath(fullfile(pwd,'models','unifiedV1'))
sourceFile = fullfile(productionOutputDir,'results.mat');
rescue = runPhaseV1Rescue(sourceFile);
```

Default targets, in continuation order: FeatureSFPhase .70, Columnar .80,
FeatureSFPhase .80, Columnar 1.00, FeatureSF 1.00. Starts are the original
same-cell best, nearest available lower fraction of the same decoder, and
the adjacent less-restricted primary decoder at the same fraction when
available (Columnar -> FeatureSF -> FeatureSFPhase). Improved earlier rescue
cells can supply later warm starts. Stable cells are read only as donors.
Only physical [gOpto1 gOpto2 gOpto3 etaNorm] values transfer; baseline
visualGain/sigmaRel values and normalized coordinates always come from the
target's saved baseline and are asserted unchanged.

```matlab
options.Targets = {'FeatureSFPhase',.70; 'Columnar',.80};
options.NumRandomStarts = 2; % Optional; default zero.
options.AdditionalOptoStarts = [1 10 100 1]; % Optional ordered physical starts.
rescue = runPhaseV1Rescue(sourceFile,options);
```

Random starts use a reproducible target-specific seed, sorted uniform log1p
drive coordinates and uniform etaNorm within the existing bounds. Explicit
starts must obey the existing bounds and ordering. Warm starts receive no
additional production-restart jitter. Fits run sequentially, building one
target cache at a time, with the source's unchanged OptoEvaluations/Tolerance
and existing objective/optimizer. Joint diagnostics are disabled for rescue
to prevent baseline refitting. The extra initial total-NLL evaluation is
outside the optimizer budget. FeatureSFPhase 1.00 is rejected as a redundant
target: use FeatureSF 1.00. Before any all-complex target fits, the runner
asserts exact equality of both feature caches' prediction inputs and their
predictions for identical parameters on all cluster contrast grids.
This does not claim equality between independently calibrated baselines.

All new files go to outputs/unifiedV1PhaseRescue/rescue-<timestamp>, with
one checkpoint per start plus rescue-results.mat, rescue-attempts.csv and
rescue-comparison.csv. Original production files are never written.
Each attempt reports decoder, fraction, initialization source, initial/final
total NLL, initial-minus-final improvement, improvement versus the original
best, exit flag, opto convergence, baseline convergence, all four opto
parameters, ordering activity, status/error and checkpoint path.
Initial/final NLL includes the target's fixed baseline contribution.
rescue.best retains the original incumbent unless a completed finite rescue
has a lower NLL; the comparison table reports this protected selection.
Targets execute in supplied order. Repeated invocations create separate
rescue directories and do not automatically resume earlier rescue runs.

## Final selection and figures

```matlab
clear functions
addpath(fullfile(pwd,'models','unifiedV1'))
final = finalizePhaseV1(productionOutputDir,rescueOutputDir);
```

Both inputs may instead be the explicit production results.mat and rescue
rescue-results.mat paths. Both source runs must be complete. Finalization
loads every production restart (plus the saved best) and every rescue attempt.
For each configured decoder/fraction it selects the exact lowest eligible
NLL, retaining the complete fit record and associated frozen baseline.
Eligibility requires completed finite fits, positive opto AND all baseline
exit flags, unchanged baseline/noise metadata, existing bounds/order, and
reproduced condition and total NLL on the saved production observations.
Missing converged cells stop finalization; unconverged fits never fill gaps.
The saved candidateAudit records eligibility and rejection reasons.

NLLTolerance defaults to 1e-6 (absolute NLL units), configurable as the third
argument struct('NLLTolerance',1e-6). It is used for score reproduction and
improvement/tie labeling. The exact minimum still wins: a rescue lower by
1e-8 may be selected, but is labeled NumericalTie, not RescueImprovement.
The reference is the lowest eligible converged production NLL. If no eligible
production fit exists but a rescue does, that reference and improvement remain
NaN; provenance identifies the rescue without inventing an improvement.
Exact equal minima retain production by candidate order.

Every invocation writes a new outputs/unifiedV1PhaseFinal/final-<timestamp>
directory containing final-results.mat (variable result),
final-model-comparison.csv, final-cluster-parameters.csv and
final-fit-provenance.csv. Provenance contains source run/checkpoint, restart
or rescue-start index, convergence, baseline checkpoint, individual parameter
bound flags, ordering activity, and tolerance-aware improvement/tie labels.
Source results and checkpoints are never modified.

Dense predictions and summaries are rebuilt from selected parameters.
Existing plotPhaseV1Forward and plotPhaseV1 regenerate Figures 00-05 in PNG/PDF,
including rescued biasing/masking, historical fits and fraction sensitivity.
No optimizer or baseline fitter is called. At fComplex=1 both selected feature
parameter vectors are separately evaluated through BOTH feature caches; their
predictions and condition/total NLL must agree for identical parameters.
Independently selected fits retain their own parameters/baselines; this check
does not transplant a FeatureSF rescue into FeatureSFPhase.

## Validation and outputs

Pre-fit full-resolution self-tests cover explicit T0/T90 templates and
pairings, direct full-class versus reduced-cache predictions, task-center
simple phase selectivity, approximate physical input-phase invariance of the
complex task channel, conserved mass, strictly nested primary weight tensors,
raw/relative unit projections, analytical weight/noise scale invariance, finite
boundary predictions, saved Weibull NLL and a MAT save/load round trip.
Finite-envelope complex phase invariance is tested at the centered task RF,
with a documented 15% relative tolerance; it is not asserted pixelwise at
stimulus edges.
Additional pre-fit assertions check 35 candidates/20 selected per target,
no coincident T0/T90 centers (minimum separation >1e-6 mm), matched sorted
physical radii (absolute tolerance 1e-12 mm), and lower mean selected radius.
Class reference means must match to relative tolerance 1e-12, with finite
positive fixed scaling. Feature-SF reads only 2 cpd but all simple phases;
Feature-SF+Phase reads simple phase 0 only; Columnar pools all SFs and phases.
Full-tensor assertions in cache construction verify identical retained weights
against the common orientation x spatial tensor. Cross-decoder tests verify
strict SF/simple-phase support subsets, identical shared values, and identical
orientation/spatial factors before fitting. Canonical DV is checked against
the unrescaled cached visual response. Projection ordering is only reported.
The same cached full pool is checked at every readout's support. Isolated
wrong-SF opto activity and an isolated phase-90 simple channel each contribute
positively to normalization at feature-readout neurons despite zero direct
weight. Removing the wrong-phase channel reduces the pool by its exact
(1-fComplex)/4 share. These are assertions to execute in the smoke test;
static source checks do not establish numerical or scientific validation.
Spatial checks recover each implemented task-channel spatial factor and compare
it to the common Gaussian. A peripheral opto component (spatial weight <0.25)
is pooled separately: the actual cached pool must contain its full unweighted
contribution, not its decoder-attenuated contribution. The direct full-tensor
prediction check includes the spatial envelope rather than expanding spatial
means into uniform weights.

Each run creates only a new outputs/unifiedV1Phase directory. Compact outputs
include parameter/NLL CSVs, measured block and cluster metadata, unit-projection
tables, fit checkpoints, PC, DV/normalization diagnostics and the saved config.
Full populations are omitted unless SaveFullPopulation=true.

A compact geometry/forward diagnostic (PNG and vector PDF) is generated before
behavior fitting, also when RunFits=false: ellipse, candidate/selected sites,
visual-response envelope, matched radial CDFs, raw/relative projections, canonical visual DV, pool bars,
and the common spatial factor recovered from the actual decoder weights.
Five additional figures (PNG and vector PDF) are generated after fits:
1. Parallel-class architecture and both opto targets.
2. Actual spatial responses, phase maps, T0/T90 and all three decoder tensors
   with common weight color scales. Each readout has its own row of complex
   orientation x SF, simple phase-0/phase-90 orientation x SF, and simple
   phase x SF weights at orientation 0 (from implemented weights, not schematics).
3. Biasing=Pcon-Pincon and **Masking=(Pcon+Pincon)/2-Pbaseline**, in percentage
   points, for all three readouts and clusters. This requested sign is intentionally the
   opposite of the older pipeline's masking definition, only in this version.
4. The 3 x 4 primary psychometric comparison: three readouts plus Weibull,
   showing exactly the fitted counts for all three clusters.
5. Fraction sensitivity and effective gOpto across power clusters, highlighting
   .70 as primary and 1.00 as a boundary control.

Observed deltas use exact intersections of the saved bins. A smoke run only
plots its .70 points; it does not claim to have executed the sensitivity grid.
The production grid and scientific/visual QC require separate execution.
