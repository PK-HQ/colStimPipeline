# Full usable L-chamber behavioral target review

2026-10-05. Primary neural-matched target: **Power Cluster 2**, with Cluster1/3 as lower/higher power generalization targets and All-L as a descriptive benchmark. Targets are measured behavior using established definitions; no decoder or psychometric fit was run.

## Scope and fixed grouping

The finalized statisticsL-final43.mat archive contains 43 L-chamber blocks. The existing explicit exclusion 20230811R4 (block3) is retained: **42 usable blocks**, spanning differing column counts. Existing saved power boundaries 0.0517292806 and 0.1323817451 mW are reused without reclustering. They exactly reproduce the saved memberships of the established 20-block, 16-24-column subset. Other 22 usable blocks are included in the full target and explicitly inventoried. Archive behavior across dates is used as requested; no September neural data are analyzed.

These saved power groups were established partly using behavioral effect; their descriptive ordering is not independent causal proof of a dose-response. Pooling powers into one curve is not the primary constraint. Per-bin contributors vary, so not every point uses all blocks. The established selected20 fits remain separately labeled and are not mislabeled as full42 fits.

## Established block targets: full42

| Saved power band | Usable blocks | Mean block bias +/- SD (pp) | Range (pp) | Mean masking (pp) |
| --- | --- | --- | --- | --- |
| 1 | 9 | 10.5556 +/- 10.3162 | -5.0000 to 25.8333 | 0.3395 |
| 2 | 17 | 19.0903 +/- 8.4576 | 5.0000 to 39.2857 | 4.4968 |
| 3 | 16 | 28.4985 +/- 9.2129 | 13.5714 to 40.8333 | 11.0893 |
| All-L | 42 | 20.8455 +/- 11.2743 | -5.0000 to 40.8333 | 6.1174 |

Biasing = Pcorrect(congruent) - Pcorrect(incongruent). Legacy masking = Pbaseline - (Pcon + Pincon)/2: positive masking denotes an accuracy loss. The opposite Phase-V1 convention is separately labeled in the subset export. Block means reproduce the existing weightedMeanForPlot convention, with double C0 weight. SD is across blocks, not an uncertainty interval on the mean.

At physical C0 visual congruency is undefined. Historical folded C0 labels are retained only to reproduce established behavioral metrics; they are not neural condition labels. Actual R3 C0 pattern steering is reported directly as choice90.

## Curves, contrast dependence and asymmetry

lFullUsableCurves.csv gives baseline, congruent, and incongruent measured accuracy curves by saved band and All-L. lFullUsableEffects.csv gives contrast-specific congruent/incongruent effects relative to baseline, biasing and masking. No interpolation or smooth fitted overlay is used. Opto steering is strongest at low/intermediate contrasts and generally decreases near high-contrast accuracy ceiling; do not infer strict monotonicity at every sampled bin.

For Cluster2, C0 folded biasing is 24.17 pp; contrast bins10/15/20 give 25.28/18.00/24.29 pp. Corresponding masking is -4.31/0.24/7.38/11.79 pp. The full CSV preserves higher bins and varying counts. Across-block Cluster2 biasing spans 5.00 to 39.29 pp; R3's historical 30 pp lies within this range.

lFullUsableBlocks.csv preserves O0 and O90 side-specific biasing/asymmetry, column count and per-block power. Asymmetry is descriptive and not turned into arbitrary pattern gains. The established20 subset has Cluster2 mean O0/O90 biasing 17.24/16.52 pp. Full42 includes wider recruitment sizes (1 to 34.5 saved average columns), so full-versus-subset differences are not power effects alone.

## Established20 subset, saved fits and midpoint limitation

The historical selected20 subset has band Ns 5/7/8. Mean block biasing +/- SD is Cluster1 4.33 +/- 6.25, Cluster2 17.98 +/- 7.76, Cluster3 29.69 +/- 9.75 pp; All20 19.25 +/- 12.94. Mean masking is -0.22/-0.71/+12.33 pp. Both full42 and this stricter comparison subset are exported.

lBehaviorSavedFits.csv exports saved Weibull [A,B,alpha,beta] parameters and convergence fields for the established subset. Cluster2 saved merged baseline/congruent/incongruent parameters are respectively [0.02457248,0.5,14.63056562,3.07398891], [0.03090239,0.63757686,14.87556857,1.70493449], [0.07901953,0.36242314,14.85312495,2.79805797]. These are archived fits, not new fits to full42.

**Signed-choice psychometric midpoint shifts are unavailable in this finalized archive.** They are exported as NaN with an explicit reason. Weibull accuracy thresholds alpha are not signed-choice midpoints and are not substituted. A new fit was prohibited, so this requested quantity remains unavailable rather than manufactured. Contrast-specific measured pattern-choice differences remain available for January.

## Aggregation provenance and validation

Historical 5% contrast bins use MATLAB half-away-from-zero rounding; measured percentages are converted with the existing nominal n=20 at nonzero points and n=40 at C0, then merged. These k/n values are the historical aggregation convention, **not recovered underlying raw trial counts**. Per-block measured percentages are the source of the target. Saved subset merged counts and curves reproduce exactly (maximum error0); established weighted block averages also reproduce exactly. Full42 uses the identical convention, not a new metric.

Source: \\172.17.49.6\data\Chip\Meta\summary\statisticsL-final43.mat, SHA256 8e54d82a087dd7c8d7f14b6705dbcd74566cf10c44129fa6840a01781efcb164. See lBehaviorTargetProvenance.json and lBehaviorScopeInventory.csv. Fixed bands and both selections are covered by the 20/20 targeted tests. No animal/archive writes or new model parameters.

## Output package and review stop

`outputs/unifiedV1Phase/l-chamber-behavior-targets/` contains lFullUsableCurves.csv, lFullUsableEffects.csv, lFullUsableBlocks.csv, lFullUsableSummary.csv, and lBehaviorScopeInventory.csv. The separately retained established subset uses lBehaviorCurves.csv, lBehaviorEffects.csv, lBehaviorSavedFits.csv, lBehaviorBlocks.csv, lBehaviorClusterSummary.csv, lBehaviorNativeChoices.csv and lBehaviorPowerBands.csv. lBehaviorPowerTargets.svg/png displays measured power-stratified curves and effects. This figure was visually checked.

Recommendation: use full usable Cluster2 as the primary empirical behavioral target; retain the saved20 subset for direct historical-model comparison. Preserve explicit power organization for eventual frozen-encoder Columnar/FeatureSF/FeatureSFPhase comparisons. No decoder fits are authorized here. Stop for scientific review alongside R3_NEURAL_BEHAVIORAL_BRIDGE_REVIEW.md; keep this milestone uncommitted.
