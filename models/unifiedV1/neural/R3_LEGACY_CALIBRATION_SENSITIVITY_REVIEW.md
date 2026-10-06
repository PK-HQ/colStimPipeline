# R3 legacy-calibration sensitivity analysis — supplementary only

2026-10-06. Accepted interactive MATLAB run complete (R2023b Update11; four adapter tests pass).
Supplementary results validated; canonical Cluster-2 refresh remains blocked.

## Scientific distinction

**Canonical result:** a proper Cluster-2 R3 upstream refresh remains blocked by
calibration provenance. The validated R2 signed calibration predictor used
Cluster-1 visualGain=0.010000002423038513, whereas the saved Cluster-2 visualGain
is 0.0284914350460654. No validated Cluster-2/R2 calibration has been established.
The existing Gaussian/SSE fitting framework cannot identify the requested proper
Cluster-2 R3 state through that calibration. Canonical handover/UPGRADES conclusions
remain unchanged. No decoder donor is selected.

**Supplementary sensitivity question:** What happens if R3 replaces R4 while the
entire previously validated Cluster-1 calibration/fitting framework is held fixed?
All resulting N0–N3 states are explicitly labelled **legacy Cluster-1-calibration
R3 sensitivity states** and have CanonicalDonorEligible=false. They must never be
used to select the common upstream donor for decoder fitting.

## Preserved scientific setup

- Reference donor: saved Columnar, fComplex=0.70, Cluster 1.
- Fixed visualGain=0.010000002423038513; no Cluster-2 substitution.
- Fixed R2 affine a=0.00021244563475114026, b=0.028151331512432903.
  The calibration is used for signed orientation projection only, never net activity.
- N0 physical [gOpto1,etaNorm]=[0.05926234438084618,6.136021842679357].
- N1 gain-only, N2 normalization-only, N3 joint: identical existing parameterization.
- gOpto1 bounds [0,1.0436616252684185], etaNorm [0,10]. Frozen gOpto2/gOpto3 and
  all remaining upstream/decoder fields are untouched.
- Eight original saved-condition contrasts at C0/C40; no intermediate-contrast
  interpolation or physical-C0 pooling in the loss. Distinct C0 condition groups
  retain their distinct saved-valid trials and shared R2 baselines.
- 5000 replicates, mt19937ar seed4172603, grid count25; same draws/optimization,
  Gaussian covariance stability gate and same-residual ordinary SSE fallback.
- Existing RMSE/MAE/Pearson/Spearman/sign agreement, starts, profiles and Jacobian
  identifiability assessment retained. Existing trial-bootstrap CIs are conditional
  measurement uncertainty; sampled parameter profiles are descriptive envelopes.
  No parameter bootstrap, AIC/BIC, likelihood-ratio inference or new objective added.

Model signed residual: b*(modelOpto-modelBaseline)-empiricalSignedDelta.
The model prediction is calibrated; native empirical signed projections, validity
and trial identities are independent of the affine coefficient estimation.

## Mechanical substitution and provenance

prepareJanuaryR3LegacyFit loads the validated R3 per-trial signed projection cache
and actual R3 TS. It verifies source hashes, exact visual/target identities, frozen
calibration/donor equality, saved-valid slice/TS identities and all model predictions.
Legacy R4Condition/R4Observation names remain private API slots; TargetRunID and
OptoCondition identify the actual R3 observations in exports/results. The actual
bootstrap recomputes projections from native R3 DataTrial and asserts cache equality.
Endpoint opto trial counts are 10/10/10/9/10/10/10/10; R2 groups retain 12 each.
The saved Y: checkpoint path is rebound to the identical hashed UNC file only.
No masks, observables, encoder mechanisms, calibration, source data, fitter,
evaluator or bootstrap routine were modified.

The new runner hook preserves R4 as its default. The supplementary validation entry
point explicitly selects R3. Existing accepted MATLAB suites are not rerun merely
for reassurance; four new adapter checks cover frozen forward predictions, actual
R3 observations/identities, calibration transport rejection and seed-change rejection.

## Validated supplementary results

| State | gOpto1 | etaNorm | Gaussian objective | RMSE (dF/F) |
|---|---:|---:|---:|---:|
| Reference N0 | 0.05926234438084618 | 6.136021842679357 | 621.269487 | 0.000938037 |
| Gain-only N1 | 0.6062235421051203 | 6.136021842679357 | 6.977462 | 0.000120465 |
| Normalization-only N2 | 0.05926234438084618 | 0 (lower bound) | 615.591860 | 0.000933994 |
| Joint N3 | 0.5952772527126664 | 5.546961636328838 | 6.969821 | 0.000124751 |

**Supplementary preference: gain-only.** It captures nearly all improvement;
joint improves the quadratic by only0.00764067 and has worse unweighted RMSE.
Normalization-only fails. Every state remains labelled a legacy Cluster-1-calibration
R3 sensitivity state; none is eligible to become a canonical decoder donor.

The old R4 gain-only/joint states score550.01694/546.79529 on the SAME R3 covariance,
with RMSE0.000883208/0.000881061. R3 substitution therefore materially changes the
inferred effective gain under this fixed legacy observation framework. Own-R4
objectives11.40283/11.21999 cannot be compared directly to own-R3 quadratic values
because the empirical covariance differs. Old gain-only g=0.087754739 and old joint
g=0.085215643 eta=0 are historical R4-derived states, not decoder donor candidates.

The existing5000-replicate mt19937ar bootstrap (seed4172603) passes its Gaussian gate:
covariance condition16.70108; split-covariance relative difference0.0528544.
Individual measurements retain the saved95% intervals in januaryNeuralUncertainty.csv.
These quantify conditional trial sampling, not calibration uncertainty or parameter
confidence. No new parameter bootstrap was added. The joint descriptive gain profile
spans[0.472781102,0.760923343], eta spans[0,10], Jacobian condition29.23016 and
sensitivity cosine0.976875. Separate identification is unsupported. Do not biologically
interpret the interior joint eta estimate or the normalization-only boundary as proof
of absent normalization.

Gain-only and joint reproduce the qualitative signed-interaction pattern: congruent
negative, incongruent positive. Individual empirical signed-interaction intervals
include zero; net attenuation is the stronger calibration-independent diagnostic.
SNR net R3 estimates (V0/O0,V0/O90,V90/O0,V90/O90) are
[-0.012399934,-0.009522647,-0.010684364,-0.014585571] dF/F. Accepted pooled diagnostics
stay outside the fitting objective. Combined R3-minus-R4 net modulation is
-0.00577249 (95% trial interval[-0.01033049,-0.00119288]); combined signed modulation
is-0.000367397 (interval[-0.000653965,-0.0000776401]). No net calibration/model
mapping or new mechanism follows from these supplementary results.

Upstream architecture may remain provisionally frozen. The proper Cluster-2 R3
parameter refresh is still blocked by calibration provenance. The newly authorized
decoder donor is the independently saved Reference FULL parameter vector from the
historical januaryNeuralFit.mat result.FrozenFullParameters, with its Cluster-2
visualGain0.0284914350460654/gOpto2=1.0436616252684185/eta6.136021842679357/fComplex0.70.
This is a fixed comparison reference, not an R3 optimum, and is separate from the
legacy-calibration sensitivity states above.

## Post-fit reporting outputs

The milestone saves all four parameter states and existing fit/uncertainty/profile
outputs. r3VersusR4FitMetrics.csv compares historical R4 results and fitted R3
sensitivity results, and scores each historical parameter state on R3 using the SAME
R3 covariance. Own R4/R3 quadratic values have different target covariance and should
not be interpreted as improvement on the same likelihood scale.

Net attenuation and signed interactions use the already-validated canonical R3
empirical diagnostics only after fitting. Model signed interaction diagnostics use
existing signed predictions; no calibrated net mapping exists or is introduced.
Accepted physical-C0 pooling/diagnostic bootstrap remains separate from the original
eight-condition fitting/bootstrap convention. Results retain both identifiability
assessments for review. Numerical preference among supplementary states may be
reviewed only within this sensitivity analysis; canonical donor eligibility is false.

## Executed MATLAB milestone (historical command)

Codex static MATLAB analysis and36 input/provenance checks passed. The user ran
this single interactive milestone successfully; unchanged runtime code is accepted
and is not rerun for reassurance:

```matlab
taskRepo = '\\172.17.49.6\data\users\PK\colStimPipeline';
addpath(fullfile(taskRepo,'models','unifiedV1','neural'));
sensitivity = validateJanuaryR3LegacyRefresh();
```

Default output: outputs/unifiedV1Phase/r3-legacy-calibration-sensitivity/.
Existing completed results are protected from overwrite. Tests/provenance must pass
before optimization. The runtime record, MAT/CSV agreement and source hashes have been reviewed.
closeJanuaryR3LegacySensitivity.py passes21 closure checks.

A supplementary local checkpoint/tag is now explicitly authorized. Decoder work is
authorized separately with the independently saved common Reference donor, never
these sensitivity states. No canonical Cluster-2 parameter fit or push is authorized.

## Changed files in this supplementary implementation

- Modified: runJanuaryNeuralFit.m (R3 input hook and explicit supplementary provenance),
  plotJanuaryNeuralFit.m (actual R3 labels and supplementary title).
- Added: prepareJanuaryR3LegacyFit.m, validateJanuaryR3LegacyRefresh.m,
  tests/testJanuaryR3LegacyRefresh.m, auditJanuaryR3LegacyRefresh.py, this review.
- Generated: sensitivity static input audit/observation comparison under outputs;
  docs/REPO_MAP.md updated solely for the three new MATLAB files.
- HANDOVER/UPGRADES now record the supplementary closure and separately authorized
  saved-Reference decoder phase; the canonical calibration-block conclusion is preserved.
- Unrelated working-tree changes and protected tags are preserved; only scoped
  supplementary code/results/documentation enter the authorized local checkpoint.
