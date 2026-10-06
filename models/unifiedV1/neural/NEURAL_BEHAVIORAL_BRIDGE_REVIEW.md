> Canonical status superseded: this R4 analysis is retained as a Cluster1 low-power sensitivity case.
> R3 (Cluster2) is now the verified canonical candidate. See R3_NEURAL_BEHAVIORAL_BRIDGE_REVIEW.md.
> The R4 numerical outputs remain preserved; they must not define the canonical January conclusion.

# Empirical neuralâ€“behavioral contrast bridge â€” scientific review

## IMPLEMENTED

The validated mechanism-localization milestone is checkpointed locally at
`faffe8a40be7bfa084e26f901c0191713bfbb393`, annotated tag
`unifiedV1Phase-mechanism-localization`. The feasibility checkpoint remains intact.
No push. This bridge is a new, uncommitted empirical comparison layer.

The analysis joins actual same-day January 26, 2024 R2 visual-only/background-light
measurements and R4 patterned-opto measurements (summary block 36). It covers all
recorded relevant contrasts: baseline 0/6/9/11/40%, opto 0/8/12/14/40%. Raw measurements
are retained at all contrasts; only 0 and 40% permit an exact baseline subtraction.
There is no interpolation, contrast bin substitution, new psychometric fit, decoder
estimate, or mechanistic model fit.

Neural quantities are native 512x512-map arithmetic means in the canonical SNR ROI.
Iso-/ortho-tuned columns use the unchanged historical binary column supports, referenced
to visual orientation. Historical local apertures 74 for O0 and 64 for O90 remain
secondary; contour 1 is sensitivity only. These local apertures differ in area/shape:
all summaries are means, and differences between patterns are not pure amplitude tests.
Source native maps remain unchanged, with no new spatial transform/filter/padding.

Delivered opto drive means delivered stimulation, not a neural response. The actual
pattern filename, gain, pulse-on/off durations, pulse count and delay are constant
across contrast within each O pattern. The effective neural opto response is
`R4(visual + opto) - R2(visual only)`. Its interaction modulation is that difference
at C40 minus the corresponding pooled-C0 difference. Purely additive visual drive
cancels in this difference-of-differences. No contrast-dependent delivered input was
introduced; distinct O0/O90 bitmap settings are recorded without additional free gains.

The measured behavior is the existing empirical choice-probability curve, not an ideal
decoder. Saved `CountCondSuccess`/`CountCondTotalValid` give P(choose 90): success/N for
nominal V90, (N-success)/N for nominal V0. This matches the canonical saved behavioral
summary and the historical `plotPsychometricFit.m` conversion. The current signed-choice
pipeline (`fitPsyMLE2.m`, `aggregatePsychometricCountsByPowerCluster.m`) also represents
these choice curves. Its assumed trial-count reconstruction is not used: actual saved
counts are available here. The bridge reports the baseline-relative shift in probability
of choosing the opto orientation, in percentage points. Positive means toward that
orientation. A fitted midpoint is a curve-wide quantity, not a per-contrast measurement;
none is saved in the canonical summary's behavioral fields, so midpoint shift is NaN
and no new fit is substituted.

The established within-R4 behavioral biasing measure is congruent minus incongruent
accuracy at positive contrast. It equals P(choose 90 | O90) minus P(choose 90 | O0)
for either visual orientation. This measure is available at every recorded R4 contrast.
At C0 only the physical pattern choice difference is reported; congruency is undefined.
The baseline-relative shift is retained as a separate descriptive comparison.

C0 has no visual orientation, iso/ortho definition, or congruency. Both nominal visual
labels are pooled using underlying saved-valid neural trials or actual behavioral counts,
separately by O pattern. C40 comparisons reuse those physical pools. Column0/Column90
and the original absolute 90-minus-0 projection remain available at C0; iso/ortho fields
are explicitly unavailable there. In interaction calculations, C0 is expressed on the
stated C40 comparison axis, rather than assigned a physical visual orientation.

## VALIDATED

- 12/12 targeted Python tests pass, including exact-contrast matching, C0 counts,
  reference-frame signs, native trial identity, endpoint reproduction and covariance.
- New all-contrast extraction reproduces every accepted endpoint trial observable with
  maximum error 0. Frames 4:10, normalization/anchor 1:3, and source hashes are unchanged.
- Measured behavioral percentages reproduce the saved summary to 1.42e-14 percentage points.
- 120 saved-valid neural trials from R2 and 199 from R4 are retained. Behavioral counters
  contain 120 and 200 completed visual-condition choices, respectively. These are different
  validity definitions and are not forced to agree.
- Pooled C0 neural Ns: R2=24, O0=19, O90=20. Behavioral Ns: 24, 20, 20.
  Every C40 neural comparison has R2 N=12 and R4 N=10; corresponding behavioral Ns also
  equal 12 and 10. Intermediate R2 conditions have 12 trials; R4 conditions have 10.
- Existing 5,000 bootstrap draws, seed 4172603, supply endpoint intervals. Their shared
  baseline and C0 covariance is preserved, including the combined mean. No new bootstrap
  or optimization was run. Raw intermediate means have trial SE, not invented bootstrap CIs.
- Behavioral raw probabilities use 95% Wilson intervals; baseline-relative differences
  use independent-group Newcombe score intervals. Ceiling observations retain nonzero
  uncertainty. These are descriptive intervals, not multiplicity-adjusted confirmatory tests.
- The six-panel SVG/PNG was rendered and visually inspected. Neural and behavioral units
  are separate; no affine signed calibration was applied to net measurements.

## OBSERVED

### 1. Does measured visual drive rise with contrast?

Yes for net response from C0 to C40 in both visual orientations. Raw pooled baseline
C0 net mean is 0.00346835 dF/F. C40 means are 0.02323618 (V0) and 0.02693679 (V90).
Intermediate measurements are noisy and not strictly monotonic; no monotonic curve was fitted.
The visual-referenced binary columnar increase is positive in both point estimates,
but resolved by its interval only for V90.

| Visual orientation | Net C40âˆ’C0 (dF/F), 95% CI | Isoâˆ’ortho C40âˆ’C0 (dF/F), 95% CI |
|---|---|---|
| V0 | +0.01976782 [+0.01283961, +0.02650445] | +0.00077576 [-0.00019333, +0.00174626] |
| V90 | +0.02346844 [+0.01854446, +0.02830793] | +0.00866866 [+0.00760628, +0.00974689] |

### 2. Does the effective neural opto response attenuate?

Yes in the primary net statistic: C40âˆ’C0 modulation is negative in all four point
estimates. The pooled C0 net effects are small and their intervals cross zero; the
C40 effects are negative. Use additive modulation rather than unstable ratios.

| Condition | Effective net at C0 | Effective net at C40 | Net interaction, 95% CI (dF/F) |
|---|---:|---:|---|
| V0/O0 | +0.00072791 | -0.00521602 | -0.00594393 [-0.01510092, +0.00309836] |
| V0/O90 | +0.00130518 | -0.00506934 | -0.00637453 [-0.01423227, +0.00163152] |
| V90/O0 | +0.00072791 | -0.00647314 | -0.00720105 [-0.01320066, -0.00107925] |
| V90/O90 | +0.00130518 | -0.00327787 | -0.00458305 [-0.01145090, +0.00213357] |

Combined mean net interaction = **-0.00602564 dF/F**, 95% bootstrap CI **[-0.01147429, -0.00050653]**.
The combined interval is below zero; not every individual interval excludes zero.
This is an ROI-mean matched-block effect, not evidence identifying a particular inhibitory
circuit or a calibrated model population magnitude.

### 3. Does measured behavioral opto bias attenuate?

The magnitude of the baseline-relative choice shift falls to zero in the C40 point
estimates, but the expected direction is not supported for both patterns at C0.
Actual C0 choices are:

| Physical C0 group | Choose 90 / completed | Choose 90 | Shift toward opto orientation, pp (95% CI) |
|---|---:|---:|---|
| R2 baseline | 12/24 | 50% | â€” |
| O0 | 5/20 | 25% | +25 [âˆ’3.69, +48.15] |
| O90 | 3/20 | 15% | âˆ’35 [âˆ’55.98, âˆ’6.93] |

Both patterns favor 0-degree choices relative to baseline. O90 is therefore an
opto-orientation-opposing shift in this block, not the expected bias toward 90 degrees.
No label was flipped to match the expectation. The count conversion was independently
checked against the accepted saved summary.

At C40, baseline is 12/12 correct for each visual orientation and each R4 condition is
10/10 correct. All four baseline-relative shifts are 0 pp, with individual 95% intervals
approximately [âˆ’27.75,+24.25] or [âˆ’24.25,+27.75] pp. This ceiling does not prove that
all cortical influence disappeared. Exact intermediate baseline-relative behavioral
shifts cannot be estimated without interpolation or a new fit because contrasts differ.
This single block therefore supports an endpoint reduction in the observed baseline-relative
choice difference, but not a general monotonic, opto-aligned behavioral attenuation law.

The established within-block biasing measure gives the following percentage-point
differences. It does not show consistent positive steering toward the opto orientation.
Intervals and exact counts are retained in `januaryBridgePatternBias.csv`.

| Contrast (%) | V0 biasing (pp) | V90 biasing (pp) |
|---|---:|---:|
| 0 | âˆ’10, one pooled physical pattern difference; congruency undefined | â€” |
| 8 | âˆ’20 | +20 |
| 12 | 0 | âˆ’10 |
| 14 | 0 | âˆ’10 |
| 40 | 0 | 0 |

### 4. What happens to iso- and ortho-tuned components?

Both effective components decrease from C0 to C40 in all four point estimates.
The following are changes of baseline-subtracted effects, not raw visual responses:

| Condition | Iso interaction | Ortho interaction | Isoâˆ’ortho interaction, 95% CI (dF/F) |
|---|---:|---:|---|
| V0/O0 | -0.00573531 | -0.00632142 | +0.00058611 [-0.00079803, +0.00188589] |
| V0/O90 | -0.00688311 | -0.00669801 | -0.00018510 [-0.00156405, +0.00125363] |
| V90/O0 | -0.00846631 | -0.00653004 | -0.00193627 [-0.00312751, -0.00076801] |
| V90/O90 | -0.00452467 | -0.00494919 | +0.00042452 [-0.00180943, +0.00255568] |

Only V90/O0 has a resolved binary difference: iso-tuned activity loses more than
ortho-tuned activity. Because O0 is ortho-tuned relative to V90, this corresponds
to a relative preservation of the opto-aligned component, not an absolute increase
in that component. The other binary differences remain unresolved.

### 5. What drives the positive signed interaction?

The original continuous projection is opto aligned, whereas isoâˆ’ortho is visually
referenced. They must not be silently interchanged:

| Condition | Continuous interaction, opto aligned | Same continuous interaction, visually referenced |
|---|---:|---:|
| V0/O0 | +0.000011642 | +0.000011642 |
| V0/O90 | +0.000366788 | -0.000366788 |
| V90/O0 | +0.000365631 | -0.000365631 |
| V90/O90 | +0.000407532 | +0.000407532 |

The combined opto-aligned value remains +0.000287898, CI [+0.000067425, +0.000503869], in the existing empirical projection units.
It is positive in all four point estimates; on a visual axis the two incongruent
signs are negative. The binary results exclude a general whole-iso-population
increase as the explanation for the interaction. Differential decreases, fine
orientation/spatial weighting, or their combination remain possible. The only
resolved binary relative change is V90/O0. This bridge does not uniquely decompose
the continuous weighting into a biological redistribution mechanism.

## INTERPRETATION

### 6. Can the phenomena coexist without a new encoder mechanism?

Yes, they are mutually compatible as observations. Stronger raw visual drive,
a smaller effective net opto response, and reduced baseline-relative behavioral
choice displacement need not share the sign of a continuous neural difference-of-differences.
A relative orientation bias can increase while both binary components decrease.
Behavior depends on the animal's actual readout and task reliability, not this
single neural projection; C40 behavior is also at ceiling.

The completed mechanism trace already contains positive simple-cell signed
redistribution in Reference incongruent paths, outweighed by the complex population
in the frozen marginal. Joint-fit class/phase rows coincide at its normalization
boundary. These historical names denote model states, not power clusters. No new
opponent-specific suppression circuit is compelled by those findings alone.

### 7. What still requires an architecture extension?

**The bridge does not establish that an upstream architecture extension is necessary.**
The earlier frozen population observable still fails the four-sign empirical
opto-aligned interaction pattern; the feasibility exclusion remains valid for that
specific observable and fixed mixture. However, the interaction is now a clue rather
than an imposed fitting target, and there is no validated neural-to-behavior mapping
that makes its sign a behavioral requirement. O90 behavior in this block does not
follow the assumed direction, and intermediate matched controls are absent.
Consequently this phase cannot select a new circuit or justify fitting one.
This is not a claim that the existing encoder reproduces all measured neural detail.

## LIMITATIONS

- One baseline and one opto block on one day: same-day comparison is the intended
  acquisition design, but slow state drift can contribute to differences. It is
  documented, not a reason to reject the analysis or introduce a latent gain.
- Only C0/C40 are exactly matched. All intermediate raw responses/choices are retained,
  while unmatched effective effects and midpoint shifts are NaN with reasons.
- The visual-referenced columnar increase is resolved for V90, not V0. Neural and
  behavioral uncertainty is substantial; C40 behavioral ceiling limits sensitivity.
- Imaging and behavioral trial pools differ by one saved-invalid imaging trial in O0
  C0. No trial was discarded to equalize counts, and fixation-marker size was unused.
- Binary column means and the existing continuous projection use different weighting.
  Neither defines total neural activity. SNR is primary; the local-aperture and
  contour-1 interaction checks are secondary/sensitivity, not additional independent subjects.
- Fixed delivered settings are verified within pattern; O0/O90 delivery differences,
  spatial overlap, expression and state are not fitted covariates here.
- The canonical window is frames 4:10, nominal 200â€“500 ms from trial/fixation reference,
  intended about 50â€“350 ms after visual onset. Imaging-trigger clock offset remains
  nonblocking provenance uncertainty. The legacy âˆ’20 ms display shift is not applied.

## UNRESOLVED / scientific review stop

Interpret the O90 behavioral direction and between-block variability before claiming a
general opto-aligned behavioral attenuation law. Decide whether a measurement/readout
comparison is needed before any new upstream mechanism. Establish identifiability
before fitting extensions. No optimal decoder, delivered-power function, new suppression,
congruency gain, pattern-specific gain, latent state, or normalization change was implemented.

## Output package

`outputs/unifiedV1Phase/neural-behavioral-bridge/`:
- `januaryNeuralBehavioralBridge.csv`: 27 integrated physical-condition rows; raw and effective
  net/columnar responses, separate signed axes, behavior, counts, provenance, missingness.
- `januaryBridgeInteraction.csv`: 12 rows (four comparisons x primary/secondary/sensitivity ROIs).
- `januaryBridgeVisualDrive.csv`: primary baseline C40âˆ’C0 changes and covariance-aware CIs.
- `januaryBridgePatternBias.csv`: existing within-block behavioral biasing, with C0 physical pattern difference.
- `januaryBridgeBehavior.csv`: actual counts, raw choice probabilities and Wilson CIs.
- `januaryBridgeTrialProvenance.csv`: all 319 native saved-valid trial identities and SNR means.
- `januaryBridgeNativeTrialMeans.mat`: cached per-trial native observables for all contrasts;
  source native images are retained unchanged at their original locations.
- `januaryBridgeCombined.json`, `januaryBridgeProvenance.json`, `nativeCacheProvenance.json`,
  `validation.json`: combined results, input hashes, definitions, checks and limits.
- `januaryNeuralBehavioralBridge.svg/.png`: six data-only panels with explicit units.
- `NEURAL_BEHAVIORAL_BRIDGE_REVIEW.md`: this review.

New code: `januaryNeuralBehavioralBridge.py`, `plotJanuaryNeuralBehavioralBridge.py`,
`tests/testJanuaryNeuralBehavioralBridge.py`. All bridge changes remain uncommitted for review.
No additional MATLAB run is required for this bridge.
