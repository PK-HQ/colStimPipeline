# Saved phase-basis audit and conditional predictive validation

2026-10-06. **FeatureSF is strongly disfavored. FeatureSFPhase has the best aggregate full-data likelihood, but its advantage over Columnar is not robust across independent blocks/dates. Held-out validation remains mixed, and existing provenance-preserving analyses do not uniquely distinguish the two. Do not claim a proven phase-selective or labeled-line decoder.**

Conditional date-held-out deltaNLL+13.880107 favors FSP in aggregate, with only
11/21 date wins; secondary block validation gives21/42 wins. Canonical January
Cluster2 R3 is effectively tied. The nonzero-contrast phase audit remains **BLOCKED
by missing persisted decomposed normalization terms for the accepted Cluster2
Reference state and behavioral contrasts**. Persisted phase-artifact provenance
is resolved; unavailable workspace access is no longer the scientific gate.

## Resolved persisted phase artifact and precise gate

Producer: `models/unifiedV1/neural/traceJanuaryMechanismClasses.m`.
Saved file: `outputs/unifiedV1Phase/mechanism-localization/januaryMechanismClassPhase.mat`.
MAT variable: **result**. File size137602061bytes. All21 reported top-level fields
match. Full spatially resolved class/phase data were not confined to the lost
workspace `ans`; its accidental overwrite did not remove this persisted artifact.

| Field | Dimensions/class | Meaning |
|---|---|---|
| VisualNumeratorC40{1:2} | Each101x101x4x12x5,double | y,x,SF,orientation,Complex/Simple0/90/180/270; V0/V90 |
| VisualPoolC40{1:2} | Each101x101x4x12,double | Combined complex/simple visual normalization |
| Cases{1:8}.DeltaC40 / ContrastModulation | Each101x101x4x12x5,double | Historical N0/N3 phase-resolved matched effects |
| Cases opto/denominator arrays | Each101x101x4x12,double | OptoNumerator,OptoPool,C0/C40 denominators |
| Traces / FeatureChannels / Summary | Tables160x19 /7680x15 /40x14 | Spatially averaged historical summaries |

Verified read-only hashes:

- FrozenSHA256=`f14fc4021a8e1e1b9bbe0df856ced843dde05794c4ebf10b0f5f914a02cab578` matches
  `frozen-upstream-pooled-c0/januaryFrozenUpstream.mat`.
- BasisSHA256=`956c9ecbe3a0c6b2c4691a2ddea257f843f2705d373a14c14cb6ba9a9145d284` matches
  `architecture-feasibility/januaryFeasibilityBasis.mat`.
- Artifact SHA256=`de99653847c0eb22be2ac313602bcd7a780fc84b78423987af9195461a97db6f` matches the prior
  `january-r3-canonical/frozenComparisonValidation.json` record.
- Producer SHA256=`5f8e0dd054246a880d441daff35fcc8152419119288a8bb816115702e4f02dab` matches
  `mechanism-localization/classPhaseValidation.json`.
- Lineage reaches accepted `januaryNeuralFit.mat` source SHA256
  `a6f32180ffdcb4ee753ebe9a2796d81cb11f88991d9433a1254cafdb62eaed6f` and identical full Reference vector,
  upstream state SHA256`2de9e0a08de5ac0325c2f96fbc4776d45ddf7daa4809a63d0e3566b9b5d1c465`.

Same full vector does not mean same evaluated response state. These arrays use
historical Cluster1 visualGain0.010000002423038513,gOpto0.05926234438084618,
etaNorm6.136021842679357,fComplex.70, with only C0/C40 produced. The accepted
Cluster2 readout uses visualGain0.0284914350460654,gOpto1.0436616252684185,
the same eta/fComplex and the exact observed behavioral contrasts. N3 cases are
historical fitted states, not alternate Reference donors.

At historical amplitude a1, the saved pool is
`V40 = f*poolC*a1^2 + (1-f)*poolS*a1`. The complex and simple pool terms are
not persisted separately. A different amplitude cannot be recovered by applying
one scalar to that combined pool: its terms scale quadratically and linearly.
The full numerators preserve phase separation, but the mixed pool does not
identify the missing decomposed normalization coefficients. The related saved
basis also retains only mixed X/V and unit opto D/Q. Its opto arrays do not fill
the missing visual normalization separation.

`Traces`/`FeatureChannels` average over spatial coordinates; they cannot recover
the Gaussian spatially weighted decoder contributions. Full `Cases` arrays
preserve the historical response geometry but only the same mixed visual pool.
The matching consumer `compareJanuaryR3FrozenEncoder.py` reconstructs separate
pools by calling `normalize(...)`; that would regenerate upstream normalization
outputs and is prohibited. Neither producer nor consumer was executed.

**Do not regenerate normalize outputs, transport the Cluster1 artifact to
Cluster2, infer or fit missing pool coefficients, introduce another decoder or
latent gain, or modify upstream.** The no-recompute nonzero-contrast audit remains
blocked on precisely the missing persisted decomposed normalization terms.
`phaseArtifactProvenance.json` and `phaseAuditStatus.json` record this resolved state.
Earlier workspace access failures remain historical in `workspaceInventoryStatus.json`;
no further workspace inventory or modeling is requested. The scientific stopping
point is accepted and the user authorizes only the local checkpoint below.

## Deterministic C0 result with frozen FeatureSFPhase noise

The simple terms must include both visual and opto contributions. For common SF2
weight w and the same all-neuron denominator Q, existing algebra is

`S_phi = sum(w * massS * (a * simple_phi + g * optoDrive) / Q)`

`C = sum(w * massC * (a^2 * complex + g * optoDrive) / Q)`

with the nominal task sign applied to each. `a=visualGain*contrast/100`,
`massC=.70/n`, `massS=.30/(4*n)`. At physical C0, a=0 and the phase-dependent
visual term vanishes. The saved opto drive has no phase label. Hence

**S0 = S90 = S180 = S270 = Savg exactly at C0.**

Each retained simple contribution is `(3/31)*savedFSPDV`; C is
`(28/31)*savedFSPDV`. This decomposition uses saved DVs and fixed class masses,
not regenerated upstream responses. The independently saved FeatureSF DV obeys
`savedFSPDV = .775*savedFeatureSFDV` at every C0 observation (tolerance below
2e-14 absolute / 2e-12 relative). Baseline C0 is zero in all components.

All five controls use the already-fitted FeatureSFPhase raw noises
[0.00046399327155717936, 0.0021315442791948955, 0.0038644935496922874] and its unchanged canonical visual scale.
No control is rescaled or refitted. All five have **identical** C0 NLL in every
exported power/date/condition/block partition.

Primary Cluster2: 64 unique C0 observations / 648 completed choices, NLL433.999419
for each control. Nominal bookkeeping splits that into baseline116.448726,
congruent154.155839 and incongruent163.394853. All powers combined:150 observations /
1508 choices, NLL1014.281261 for each control. Physical visual orientation and
physical congruence are absent at C0; congruent/incongruent here retain the existing
nominal task labels only.

Under the historical separately fitted family noises, Cluster2 C0 favors FSP over
Columnar by1.040124 NLL and over FeatureSF by5.815303. These differences are not
phase0 selectivity: every single-phase permutation and Savg+C reproduces the
same FSP C0 prediction. Overall C0 favors Columnar by0.791502 NLL. This establishes
no phase-identity advantage at C0 in this implementation; it does not answer
whether phase0 is special at nonzero contrast or how much of its overall benefit
the phase-average control would reproduce.

## Actual leave-one-date-out prediction

Only Columnar and FeatureSFPhase participate. Each of21 folds holds one exact
behavioral TS source date, refits the existing three power-specific sigmaRel
parameters on the remaining dates, then scores the untouched date from saved DVs.
Their existing canonicalVisualDV scales, common frozen upstream, power banding,
counts, nominal labels, Gaussian link, probability clip[1e-10,1-1e-10], bounds
[.01,100] and101-point log-domain/all-basin scalar search are retained.
A Python golden-section refinement replaces MATLAB fminbnd for these scalar
noise fits; independent analytical-binomial tests and full-data replay validate it.
Replay reproduces both accepted MATLAB NLLs within1e-7 and all six noise parameters
within the stated2e-6 relative/1e-7 absolute tolerance. No accepted fit is overwritten.

Every source observation enters the test set exactly once:1188 unique conditions,
11801 choices. Training excludes all held-source aliases and block references.
All aliases are same-date in this actual dataset; no extra cross-date purge is
needed. Synthetic tests verify cross-date shared sources would be purged.
Shared baselines retain the original prespecified likelihood-owner power/noise;
there is no reassignment after seeing the test date. All date and block noise
optima are interior.

Define deltaNLL = NLL(Columnar) - NLL(FeatureSFPhase); positive favors FSP.

| Held-out quantity | Result |
|---|---:|
| Summed Columnar NLL | 6202.600677 |
| Summed FeatureSFPhase NLL | 6188.720570 |
| Summed deltaNLL | +13.880107 |
| FSP / Columnar date wins | 11 / 10 |
| Primary power Cluster2 deltaNLL | +2.415382 |
| January 2024 Cluster2 subtotal deltaNLL | -4.520926 |
| Canonical20240126R3 deltaNLL | +0.010904 |

Canonical January Cluster2 means **20240126R3**, with all Jan26 sources excluded
from training. Its30 unique observations /320 choices yield Columnar NLL
167.335452, FSP NLL167.324548, delta+0.010904,
which is effectively a tie. This differs from the broader January Cluster2
subtotal, which favors Columnar by4.520926 NLL; both are reported to avoid ambiguity.

| Held-out date | Choices | deltaNLL | Lower NLL |
|---|---:|---:|---|
| 2023-08-03 | 300 | +2.464996 | FeatureSFPhase |
| 2023-08-04 | 300 | +6.401878 | FeatureSFPhase |
| 2023-08-12 | 600 | -4.100112 | Columnar |
| 2023-08-15 | 900 | +1.117574 | FeatureSFPhase |
| 2023-08-16 | 600 | +4.209068 | FeatureSFPhase |
| 2023-08-17 | 484 | -0.688931 | Columnar |
| 2023-08-22 | 340 | -0.948957 | Columnar |
| 2023-08-23 | 628 | -0.531202 | Columnar |
| 2023-08-24 | 580 | +5.482898 | FeatureSFPhase |
| 2023-08-25 | 600 | +2.476390 | FeatureSFPhase |
| 2023-08-29 | 333 | +2.281089 | FeatureSFPhase |
| 2023-08-30 | 600 | -0.164044 | Columnar |
| 2023-09-05 | 676 | +0.506386 | FeatureSFPhase |
| 2023-09-06 | 600 | -0.645294 | Columnar |
| 2023-09-07 | 600 | -3.325372 | Columnar |
| 2024-01-09 | 520 | +3.017078 | FeatureSFPhase |
| 2024-01-12 | 500 | +0.953602 | FeatureSFPhase |
| 2024-01-18 | 520 | -0.817156 | Columnar |
| 2024-01-26 | 720 | +0.082507 | FeatureSFPhase |
| 2024-01-31 | 700 | -2.836613 | Columnar |
| 2024-02-02 | 700 | -1.055678 | Columnar |

Held-out partitions retain the previous pattern: baseline delta-3.544953,
congruent-0.581454, incongruent+18.006514; C0-0.670305, (0,10]%+10.766843,
(10,20]%+9.462779, >20%-5.679209. August+18.000648, September-3.464281,
January+0.399418, February-1.055678. Excluding the August test-date contributions
would favor Columnar by4.120541 NLL; this is a partition of completed held-out
scores, not another refit or a model-selection step.

Secondary leave-one-block-out refits also complete: FSP wins21/42 blocks. Each
fold tests the unique union of sources referenced by that block and purges them
from training. Baselines may enter multiple different block test folds;
**do not sum those folds as a unique-trial predictive likelihood**. Block panels
in partition CSVs instead allocate each source score conservatively across its
memberships. CanonicalR3's secondary block result is also delta+0.010904.

These are actual out-of-sample **noise-refitted readout predictions conditional
on the saved Reference**, stronger than the earlier fixed-fit resampling.
The upstream Reference was historically estimated on overlapping selected20
behavior, and power banding remains fixed. This is not a fully held-out upstream
training/model-selection pipeline or evidence that phase identity is identified.
No data-dependent significance threshold or extra candidate family is introduced.

## Validation, outputs and stop

8/8 new independent Python tests pass.32 analysis checks and31 additional
source/fold/partition closure checks pass. Accepted scientific source hashes and
six accepted input files remain unchanged. No MATLAB scientific code was edited;
no new MATLAB runtime gate or repo-map refresh is needed. The user now authorizes
a local completed-analysis/unresolved-identifiability checkpoint; no push.

Output root:
`outputs/unifiedV1Phase/common-reference-decoder-comparison/phase-basis-and-date-validation/`

- `c0PhaseContributions.csv`, `c0PhasePartitions.csv`: saved-DV algebra and all
  diagnostic C0 scores; only C0 is available.
- `phaseAuditStatus.json`: explicit full-audit block and required saved input.
- `leaveOneDateOut.csv`: every held-date score, training NLL, sigmaRel and bounds.
- `dateHeldOutPredictions.csv`: unique source predictions/count likelihoods.
- `dateHeldOutPartitions.csv`: contrast/condition/power/date/block allocation.
- `leaveOneBlockOutSecondary.csv`: source-purged block refits.
- `validation.json`, `closureValidation.json`: frozen-input hashes and checks.

Scientific stopping point: **FeatureSF is strongly disfavored. FeatureSFPhase has the best aggregate full-data likelihood, but its advantage over Columnar is not robust across independent blocks/dates. Held-out validation remains mixed, and existing provenance-preserving analyses do not uniquely distinguish the two. Do not claim a proven phase-selective or labeled-line decoder.**

Local checkpoint/tag: `unifiedV1Phase-decoder-comparison-unresolved-identifiability`. The checkpoint records completed analysis and
unresolved identifiability; it establishes no robust preferred decoder. No push.
Stop. No new MATLAB execution, normalization regeneration, Cluster1-to-Cluster2
transport, coefficient inference/fitting, new family, latent gain or upstream change.
