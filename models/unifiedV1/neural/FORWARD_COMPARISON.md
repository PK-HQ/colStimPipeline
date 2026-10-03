# First January fixed-parameter neural forward comparison

## Observation checkpoint

`unifiedV1Phase-neural-observation` points to
`d01b252e556e8222f36f62b589397e1b5ba2ca15` (Add January neural observation layer).
Ten intended files only: eight new observation MATLAB/test files, README,
and OBSERVATION_REVIEW.md. Executable observation code is unchanged from the
25/25 R2023b test run and regenerated/inspected QC; EOF whitespace was cleaned.
Protected earlier tags are unchanged. No push.

## Reproducible inputs and metadata

`prepareJanuaryNeuralDataset` consumes the existing validated observation MAT,
not the raw trials. It retains all 22 native 512x512 maps, reference/mask,
exact condition indices, GaborOrt/StimCon, counts and contributing slice/TS-trial
vectors, and both diagnostic projections. No merging or contrast interpolation.

Saved ProjImgGain=0 establishes no patterned opto drive for conditions 1/2.
The other 20 have nonempty ProjImg and positive saved projector gain. This
establishes active-pattern inputs, not their T0/T90 neural population targets.
Filenames alone are not decoded into target identities. Behavioral baseline
identity stays unresolved. Missing explicit target linkage stays NaN/unresolved.
An explicitly saved OptoTargetOrientation field is supported if available;
the actual current January product has no such field.

The directly referenced Phase V1 model-source metadata maps 20240126R4 to
session 113, analysis block 36, saved power cluster 1. No trial validity audit
was repeated. The source is the existing statisticsL-final43.mat and the
finalized result is outputs/unifiedV1PhaseFinal/final-20261001_005304_882/final-results.mat.
All three existing configured primary donors at fComplex=0.70 are retained
separately, without neural-based selection/ranking: Columnar, FeatureSF,
FeatureSFPhase. Their gains/noise/opto/normalization parameters are never changed.
The neural observable ignores decoder-specific weights and decision noise.
All three cluster-1 visual gains are near the existing 0.01 lower bound; this
is a limitation of the frozen behavioral checkpoint, not a new calibration.

## Exact shared upstream bridge

Canonical encoder: `buildPhaseV1Encoder`.
Behavioral path: `buildPhaseV1Cache` -> `predictPhaseV1`.
New neural observation of that same encoder: `observePhaseV1Population`.

Full grid: 101x101 x SF [1 2 4 8] x preferred orientation 0:15:165.
Complex class has squared quadrature responses. Simple class retains four
rectified RF phases [0 90 180 270], with existing fixed simpleScale. Fraction
f controls complex mass; each simple phase receives (1-f)/4 mass. Both
classes and every phase share the same existing normalization denominator.

For a=visualGain*contrast/100, the exact fraction/phase population marginal is:

```text
Q = f*poolC*a^2 + (1-f)*poolS*a + etaNorm*gOpto*drivePool + G50
R = (f*complex*a^2 + (1-f)*mean(simple,phase)*a + gOpto*drive) / Q
P_model = mean_space,SF(R(preferred90) - R(preferred0))
```

The drive term is omitted only for an explicit off input, or an explicitly
marked visual-only counterfactual. No empirical active pattern is silently
assigned a target. A new test compares the full marginal projected through
existing Columnar weights/mass to predictPhaseV1's cached DV, including opto
and class fractions. This checks the same upstream response algebra; it does
not train a new encoder or a new behavioral readout.

The model has a centered canonical visual geometry (50 pixels/degree) and
nominal cortical grid (0.08 mm/pixel), but no calibrated registration to the
imaging field. No model tensor is resized/warped into 512x512. The first
observable is a uniform spatial/SF orientation-channel opponent, chosen before
viewing the neural match. Empirical P_data is a reference-weighted dF/F map
projection. These have different units and different readout operators; their
sign/ordering comparison is exploratory, not a pixel prediction or calibrated
amplitude fit. No weights, spatial support, response scale, or offset are tuned.

## Outputs and interpretation

One milestone command `validateJanuaryNeuralForwardComparison(outputDir)` runs
only the eight new bridge tests, then the fixed forward comparison. It does
not rerun the accepted 25 observation tests or launch any optimizers.

- januaryComparison22Conditions.csv: all 22 conditions with the first configured
  parameter donor (Columnar); a deterministic view, not selection on neural data.
- januaryNeuralModelComparison.csv: 66 rows covering all three frozen donors.
- januaryForwardDiagnostics.csv: Pearson/Spearman and sign summaries, separately
  for fully represented rows and visual-component-only counterfactuals, pooled
  and orientation-separated. Exact tied ranks; no p-values.
- januaryNeuralForwardComparison.mat: includes the canonical dataset/full native
  maps, exact source/checkpoint context, comparison tables and bridge description.
- januaryFixedForwardComparison.png: empirical contrast response, model visual
  component, and scatter, separately for each frozen donor.
- januaryConditionTrajectories.png: condition-index display using each vector's
  own maximum absolute value for visualization only; original values unchanged.
- forwardValidation.txt and forwardReport.txt: runtime evidence and limitations.

MatchedModelObservable is NaN for each unresolved active-pattern condition.
ModelObservable carries the explicitly labeled visual-only counterfactual there;
ComparisonScope prevents it from being mistaken for a full opto prediction.
Only two zero-contrast/no-pattern conditions are fully represented. Their
constant zero model response cannot support Pearson/Spearman or nonzero sign
agreement. Correlations on the visual component cannot establish an opto fit.
No baseline/opto or T0/T90 causal deltas are computed with unresolved labels.

## Minimal next fitting specification — proposed, not executed

Ready for first neural-constrained fit: **NO**.

First resolve explicit condition-pattern -> targeted population orientation,
and specify a defensible neural observation/readout calibration. The imaging
projection and channel marginal are not yet the same calibrated measurement.
Their correlated contrast trends alone do not identify neural parameters.
Also resolve/obtain matched no-pattern visual responses if normalization is to
be constrained separately from opto drive. January R4's two no-pattern
conditions are zero contrast, not a visual baseline contrast series.

Conditional minimal upstream candidate: one cluster/session effective gOpto
at fixed existing etaNorm, fComplex, geometry, visualGain and all downstream
parameters. Explicitly mapped opposing targets at identical visual contrasts
could constrain the signed perturbation, after the measurement bridge is fixed.
Do not equate the parameter with mW or dF/F.

etaNorm is a second candidate only after matched no-pattern contrast baselines
and opto contrast-dependent suppression/recruitment provide separable evidence.
Do not fit gOpto/etaNorm jointly from the current scalar counterfactual match.
T0/T90 relative potency requires verified targets and optical-dose/pattern
metadata; spatial/SIRF parameters require calibrated spatial correspondence.
Exclude both from the first fit. Keep fComplex fixed at the predeclared 0.70.
Exclude all decoder weights, SF/phase readout restrictions, sigma/noise, lapses,
biases, historical visual gains/baselines and behavioral decoder NLL/ranking.

## Static validation / compatibility

New bridge code uses R2018b-era syntax/APIs, traditional name/value pairs,
implicit expansion and existing all(...,'all') model code. No modern plotting
or data-import APIs are introduced. Standalone mlint (R2023b) found no syntax
errors; this is a static check and does not prove R2018b runtime behavior.
Use the single interactive milestone command for new-code runtime evidence.

## Completed runtime and output review — 2026-10-03

User-reported interactive R2023b execution: **8/8 bridge tests PASS**, including
real-metadata regression cases and exact equivalence to the existing cached
behavioral forward algebra. Fixed forward execution completed. No MATLAB code
was changed after this passing run. The prior 25 observation tests remain valid.

Actual artifacts (tables and PNGs inspected):
C:/Users/pt8363/.codex/visualizations/2026/10/02/01a0ff05-f273-7de3-8f87-0564f8116101/january-forward

- januaryComparison22Conditions.csv (22 rows, first configured donor view)
- januaryNeuralModelComparison.csv (66 rows, all three frozen donor cases)
- januaryForwardDiagnostics.csv
- januaryNeuralForwardComparison.mat (full native maps/reference/provenance retained)
- januaryFixedForwardComparison.png
- januaryConditionTrajectories.png
- forwardValidation.txt and forwardReport.txt

Visual-component-only descriptive results, same to displayed precision for
all three frozen donors:

| Scope | Conditions | Pearson | Spearman | Nonzero sign agreement |
|---|---:|---:|---:|---:|
| Pooled | 22 | 0.93176 | 0.93977 | 15/16 |
| Saved 0 degrees | 12 | 0.88513 | 0.84614 | 7/8 |
| Saved 90 degrees | 10 | 0.95399 | 0.91088 | 8/8 |

The two fully represented zero-contrast/no-pattern conditions have zero model
response: matched Pearson/Spearman and nonzero sign agreement are undefined.
The remaining 20 matched-model values stay NaN, as intended. Their numerical
visual-only counterfactuals are explicitly labeled in the table/plots.

Both model and data show increasingly negative 0-degree and positive 90-degree
opponent responses at higher contrast. No global sign reversal is apparent.
One saved low-contrast 0-degree condition (c6, contrast 8) has a small positive
empirical projection but a negative visual-only model value. The empirical
90-degree high-contrast magnitude exceeds the 0-degree magnitude; the canonical
visual-only model is symmetric. Conditions sharing visual input can differ in
data while the counterfactual predicts identical values. Unknown active opto
contributions and observation/readout differences prevent causal attribution.

Similar donor correlations are expected here: the neural observable omits
behavioral weights/noise, opto is absent from the visual counterfactual, all
fractions are 0.70, and existing cluster-1 visual gains are nearly the same
0.01 lower bound. These results do not distinguish/rank behavioral decoders.
Repeated input conditions and small within-orientation sets are descriptive;
no p-values or calibrated amplitude-fit claims are made.

### Seven-phase completion assessment

1. Observation review/checkpoint: complete, d01b252 and new tag, no push.
2. Canonical dataset: complete, all 22 conditions retained; labels unresolved
   where no explicit saved evidence exists.
3. Existing Phase V1 interface trace: complete.
4. Initial lower-dimensional observable: complete; no unsupported imaging map.
5. Fixed comparison: visual-component forward complete; full active-opto
   condition comparison remains blocked by explicit target linkage. Only two
   trivial fully represented conditions can currently be predicted as matched.
6. Tables/plots/QC: complete for the supported observable. Opto/baseline or
   T0/T90 deltas intentionally unavailable because their labels are unresolved.
7. Next fitting specification: complete, proposed only. Ready for fit: NO.

The bounded pass has produced the first real January forward-comparison outputs.
It has not established a calibrated full optogenetic neural prediction or a
neural-constrained parameter fit. Resolve the explicit target linkage and
measurement/readout bridge before treating the comparison as such.
