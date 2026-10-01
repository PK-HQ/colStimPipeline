# Unified V1 MVP

New implementation derived from the architecture inspected in
`fullfile(DataRoot,'users','PK','FOR_YUZHI','optostim','FromYuzhi','V1Model','20260611')`.
The external source is untouched. This model does **not** claim numerical
equivalence to the legacy model or use the unavailable FuncLogGaussian/DP2PCSign.

Shared input paths use DataRoot (the Windows UNC share or `/eslab/data` on
Unix/Uranus, selected by unifiedV1DataRoot). Explicit DataRoot and input-file
options are preserved; explicit files take precedence. Benchmarks and output
directories remain relative to the repository, with unchanged names/layout.

## Architecture and code map

```mermaid
flowchart TD
 V[Visual orientation and native contrast] --> E[Quadrature RF filtering and squared energy]
 O[Target orientation, mask, columns, power] --> D[Opto population drive]
 E --> A[Visual energy plus gOpto times drive]
 D --> A
 E --> P[SF, orientation and spatial pooling]
 D --> Q[etaNorm times gOpto times pooled drive]
 P --> N[Divisive normalization]
 Q --> N
 A --> N
 N --> C[Columnar projection]
 N --> F[Frozen visual feature projection]
 C --> G[Same Gaussian decision noise]
 F --> G
 G --> B[Probability of correct choice]
```

| Modules | Role |
| --- | --- |
| buildUnifiedV1Params, makeV1RFs, computeV1Energy | Fixed 101 x 101 encoder, 12 orientations, four SFs |
| logGaussianSF, unifiedV1Filter, computeNormalization | Explicit tuning, boundary handling, normalization |
| makeOptoDrive | Targeted orientation channel; broad equal drive across SF; supplied or Gaussian masks |
| buildColumnarDecoder, buildFeatureDecoder | Two visually calibrated, frozen readouts |
| buildUnifiedV1Encoder | Shared visual-only training state |
| simulateUnifiedV1 | Full population/normalization/DV/noise/PC for one trial category |
| makeUnifiedV1Cache, predictUnifiedV1 | Cached native-grid prediction for both hypotheses |
| loadUnifiedV1Sessions | Canonical Stage=prepare observations and requested CSV benchmark scalars |
| auditUnifiedV1Memory | Pre-fit cache sizes, largest array, and parameter/computation audit |
| fitUnifiedV1Block | Baseline-only noise calibration |
| fitUnifiedV1Shared | Shared opto parameters with symmetric endpoint objective |
| unifiedV1Likelihood | Nominal binomial likelihood with invalid-prediction penalty |
| runUnifiedV1Chamber, plotUnifiedV1Block | Bounded fitting, diagnostics, comparisons and output |
| testUnifiedV1 | Focused numerical/scientific invariants |

## Equations and parameters

Let E be squared quadrature energy, L the fixed linear normalization operator,
and D the unit-gain opto population input:

```text
D(x,sf,theta) = G50 * power * spatialMask(x) * I(theta == target)
R = ((E + gOpto*D) ./ (L(E) + etaNorm*gOpto*L(D) + G50)).^PowerN
DV_d = sum(W_d .* R)
P(correct | orientation) = Phi(signCorrect * DV_d / sigma)
```

Correct signs are -1 for 0 degrees and +1 for 90 degrees. The model averages
these two category probabilities equally to match the saved merged observations.
Congruent targets match the correct category; incongruent targets are orthogonal.
Zero-contrast opto trials retain their nominated correct/target relation.
This balanced category convention is explicit; real trial counts are not reopened.
Both decoders always receive identical R and sigma for a given parameter setting.

| Quantity | Bounds/value | Scope and interpretation |
| --- | --- | --- |
| sigma | [0.02,5], log search | One/session, shared between decoders; Gaussian decision noise in calibrated DV units; baseline only, then frozen |
| gOpto | [0,100], log1p search | One/session, shared between decoders; effective excitatory input amplitude in G50 units |
| etaNorm | [0,10] | One shared value across the selected sessions and both decoders; recruitment of normalization by opto |
| G50 | 1e-6 | Fixed semisaturation inherited from the inspected entry script |
| PowerN | 1 | Fixed response exponent |
| SF distribution | peak 3.7076 cpd, sigma 1.185 octaves | Fixed clean tuning convention |
| SF pooling | sigma 0.3 octaves | Fixed clean tuning convention |
| Orientation pooling | Gaussian sigma 20 degrees, amplitude 2 plus DC 1 | Fixed, row normalized |
| Cross-orientation direct opto recruitment | 0 | Fixed; no crossOri parameter |
| Opto-specific noise/lapse/bias calibration | None | No extra parameters |

Bounds are computational MVP bounds, not established physiological ranges.
Bound hits, unfinished optimization and poor residuals must be reported, not
interpreted as evidence to add parameters automatically.

The columnar weights are proportional to -cos(2*theta), identical across all
SFs and spatial locations for a preferred orientation. Feature weights are
Rvisual90 minus Rvisual0 over the complete space x SF x orientation array,
trained at a fixed 100% contrast independent of behavioral grids.
Each weight vector is scaled so the mean correctly signed visual DV at 100%
is one. This preserves each readout pattern and removes arbitrary output gain;
sigma is expressed in these calibrated units, not physical neural noise units.

## Source-grounded components and deliberate differences

Preserved architecture: 101 x 101 pixels, 50 pixels/degree, preferred angles
0:15:165, SF [1,2,4,8], quadrature RFs, squared-magnitude energy,
SF/orientation/spatial normalization, source entry-script G50 and exponent,
and visually trained feature weights.

Explicit replacements/changes:

- logGaussianSF is a unit-peak Gaussian in log2 frequency ratio, with sigma
  in octaves. The missing helper's logarithm/width convention is not asserted.
  The source SF-distribution amplitude cancels in normalization; its small
  offset is not reproduced.
- RF/stimulus Gaussians and wrapped-angle tuning are implemented locally.
  Spatial filtering is zero-padded linear convolution with an explicit same
  crop. No claim is made about the unavailable legacy filtering convention.
- Complex pre-energy responses are available as computeV1Energy's second
  output. They are not a separate decoder feature axis in this MVP.
- Opto is injected before normalization and decoding. There are no legacy
  decoder-specific PowerOpto multipliers or constant DV offsets.
- The new columnar decoder actually removes SF identity, unlike the old
  spatially uniform decoder.
- P(correct) uses 0.5*erfc(-signedDV/sigma/sqrt(2)), exactly Phi(signedDV/sigma).
  There is no hidden d-prime conversion, trial sampling, or opto-noise term.
- No contrast-grid-dependent global response-max normalization is applied.
- Spatial masks are centered consistently; the legacy one-pixel offset is
  not inherited. Generated Gaussian masks have sigma 2.5*sqrt(numColumns).
- Nominal 20-column, unit-power Gaussian stimulation is the default fitting
  assumption, not a recovered experimental bitmap or calibrated optical power.
  Actual masks/power are explicit inputs; effective gOpto absorbs unknown drive.

## Data, fitting and interpretation

The loader calls runBillOneBlock with Stage='prepare' for cfg.BlockIdx only,
reusing billSavedData and canonical analysisBlockID/experimental-target mappings.
It loads the small saved Weibull model and selected summary variables once,
shares those preparation inputs, then releases them. ModelFile and SummaryFile
are explicit options; defaults are Chip-L mdlStructL20.mat and statisticsL-full43.mat.
No Bill MAT archive, checkpoint, prediction, or nested fit structure is opened.

BenchmarkCSV defaults to the production chamber-summary.csv. The loader reads
its BlockIdx index, then only requested rows and metadata/NLL columns. Actual
CSV NLL and WeibullNLL columns supply the Bill/Weibull benchmark scalars.
Session ID, label, cluster, nominal N and prepared Weibull NLL must match the
CSV. No alternative selection rules or guessed metadata are introduced.
Benchmark predictions are not loaded or plotted; scalar NLLs appear in the
figure title and summary. Observations alone are the fitting target.

Baseline sigma minimizes the equal-weight mean of the two baseline NLLs.
Then gOpto and shared etaNorm minimize the sum across sessions of the
equal-weight mean of the two opto NLLs. This enforces the requested matched
perturbation/noise comparison. It is a symmetric compromise calibration,
**not** two independently maximized likelihood fits or a model-selection test.
Report conditional endpoint NLLs and residuals without claiming a decoder winner.

To keep the initial run bounded, optimization uses deterministic spatial
quadrature (default 4-pixel cells) over the full-resolution encoder/pools;
all SF/orientation channels remain present. Each restart's finalist is
reevaluated with all 101 x 101 pixels and ranked by that full-resolution
objective. Final curves, DVs and normalization summaries use all pixels and
the exact native condition-specific contrast grids. No interpolation.
The initial fit is not a converged high-budget production fit unless its
recorded convergence and quadrature agreement support that conclusion.

RFs, visual energy, visual normalization pools, decoder weights, opto templates
and unit-opto normalization pools are built outside the optimizer. Identical
requested-block opto specifications share caches; the fitting cache subsamples
the full cache without filtering again. Baseline DVs are computed before fitting
sigma and frozen for calibration. Two 100%-contrast orientation energy templates
represent all requested contrasts by exact contrast-squared scaling. No caches
are constructed for unrequested sessions. Prediction temporaries process at
most four native contrasts at once; there is no interpolation or Monte Carlo.
The printed and saved memoryAudit lists major unique-cache sizes in MiB, their
logical total, the largest individual array, an algebra-workspace estimate,
cached stimulus counts, baseline/opto parameter counts and determinism.

NLL omits the same binomial constant as Bill. Bill's saved scalar NLL is a mean
over its historical simulation seeds; no Bill seeds/trials are used here.
AIC/AICc/BIC are descriptive for this constrained calibration. Per-block K=3
conservatively counts sigma, gOpto and shared etaNorm. Joint K=2*nSessions+1;
never sum the per-block penalties. Nominal N is the sum of nominal trial counts.
Weibull K=12 and Bill K=9 follow the saved fitting interfaces.
Exact shared-contrast deltaBias=con-incon and deltaMask=baseline-(con+incon)/2
are diagnostics only; they do not claim the pipeline's approximate matching.

## Run the authorized MVP

From the repository in the normal MATLAB session:

```matlab
clear functions
addpath(fullfile(pwd,'models','unifiedV1'))
result = runUnifiedV1Chamber; % Only blocks 5 and 38
```

Each run creates a new outputs/unifiedV1/Chip-L-timestamp directory containing
sanity.mat, results.mat, summary.csv and two PNGs. Output paths are fixed to
this dedicated subtree; no Bill, Weibull, reference-source or animal files
are written. The runner never interprets an empty BlockIdx as the full cohort.

SaveFullPopulation=false is the default. results.mat and sanity.mat omit full
encoder/population tensors and decoder-weight arrays. They retain compact
metadata, native observations, parameters, PC, DVs, normalization means, noise,
residuals, diagnostics, bounds/restarts, scalar benchmarks and the memory audit.
Only an explicit SaveFullPopulation=true retains result.encoder for diagnostic
calls to simulateUnifiedV1(result.encoder,visual,opto,parameters). Neither setting
retains the full fitting caches in the result structure.

## Minimum-column interface

makeOptoDrive accepts arbitrary positive numColumns including 1,2,4,8,16,32,35.
With mask=[], it generates a Gaussian equivalent-area mask.
A supplied 101 x 101 mask is used explicitly and is not reinterpreted as a
discrete column segmentation. numColumns then records supplied metadata.
fixedPerColumn retains the mask's amplitudes; fixedTotal rescales its sum to
one-column reference mass. Integrated effective budgets are exposed.
Power is an effective input scalar: mapping mW or measured activity to these
energy units still requires an explicit external calibration.

The runner optionally accepts OptoByBlock cell specifications, and each may
provide masksByOrientation={mask0,mask90}. Changing masks/column number only
changes opto drive and its normalization contribution, not RFs or weights.
No minimum-column fitting or full 20-session optimization is run by default.
