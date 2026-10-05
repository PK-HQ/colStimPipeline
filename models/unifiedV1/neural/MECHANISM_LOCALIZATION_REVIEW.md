# Mechanism localization — validated checkpoint review

All spatial/orientation/SF and phase/class diagnostics are validated. The unchanged
MATLAB run passed the coefficient, observer, frozen-prediction, identity and input-hash
checks; its saved class summaries reproduce the aggregate. No fitting or architecture change.

Terminology: Reference, Opto-gain fit, Normalization fit, Joint fit name historical model
states, not power clusters. Legacy identifiers in source and saved numerical files remain
unchanged for reproducibility. Delivered opto drive is fixed; the effective neural opto
response is the baseline-subtracted cortical effect. Iso-/ortho-tuned columns are defined
relative to the visual stimulus. The historical algebra below uses an explicitly opto-aligned
axis: this equals iso-minus-ortho for congruent V0/O0 and V90/O90, and its negative for
incongruent V0/O90 and V90/O0. No iso/ortho or congruency label is assigned to physical C0.

The feasibility tag remains unifiedV1Phase-architecture-feasibility at e7acfb0.
The localized mismatch does not establish that a new suppression mechanism is necessary.
Positive signed interaction is an empirical clue, not a hard architectural fitting target.
Purely additive visual drive cancels in the matched difference-of-differences. The next
scientific task is the empirical neural–behavioral contrast bridge.

## Principal result
The actual implementation does not have a denominator common to target and
opponent orientation channels. It has a denominator common to classes/phases at
each spatial/SF/orientation feature. Target/opponent denominator differences are
9.50–12.33% of the maximum patterned C40 denominator at Reference, and 11.09% at Joint fit.
Consequently, the simple common-orientation-denominator theorem is informative,
but is not literally an exact reduction of this encoder.

The exact model nevertheless has the same two loss mechanisms: dilution of a
fixed target input and opto-induced removal of visual response. Its frozen
congruent tuning and normalization routing give target loss greater than opponent
loss in the prescribed population marginal, with continuous-domain certificates
already validated across the allowed bounds. Incongruent visual drive favors the
opponent instead, so opponent suppression can overcome target loss. At Reference it
nearly does; it does not at Joint fit, where eta=0 eliminates that suppression term.

## Exact source and dimension trace
Source: `buildPhaseV1Encoder.m` -> `computeNormalization.m` ->
`observePhaseV1Population.m`. No source in this chain was modified.
The physical model grid is 101x101; SF=[1,2,4,8] cpd; 12 preferred orientations
0:15:165 degrees. Complex population is phase invariant. Simple phases are
0/90/180/270 degrees with the existing fixed simpleScale. Class weights are
0.7 complex and 0.075 per simple phase. All spatial/SF positions have equal
weight in the signed opto-aligned minus opto-orthogonal marginal; net additionally averages
all 12 orientation channels. Behavioral decoder weights are absent.

At visual contrast c, a=visualGain*c/100, with visualGain=.01 and a=.004 at C40.
For each feature i=(y,x,SF,orientation), define class/phase visual numerators:

    X_complex = base.complex{v} * a^2
    X_simple,phi = base.simple{v}(:,:,:,:,phi) * a
    X = .7*X_complex + .075*sum_phi X_simple,phi
    V = .7*base.poolC{v}*a^2 + .3*base.poolS{v}*a
    O = g*D_target
    P = g*eta*Q_target
    R_baseline,k = X_k/(V+G)
    R_patterned,k = (X_k+O)/(V+P+G), G=1e-6

The same O is added to every class/phase after visual RF energy/rectification.
There is no visual-by-opto numerator interaction. Denominators V+G and V+P+G
are shared across k, so arithmetic class marginalization is exact (PowerN=1).
They vary across i, including orientation. Normalization already pools locally
across SF, orientation, and retinotopic space. Shared eta does not make these
feature denominators equal.

At C0, all X_k and V are zero; O and P are unchanged. C0 is one physical state
per target. Repeated nominal labels identify C40 comparison paths only, not
congruent/incongruent C0 stimuli. No target pooling or balancing was introduced.

## Test of the proposed simpler structural form
If target and opponent really shared visual pool V and opto pool P, let
DeltaO=O_t-O_o and DeltaX=X_t-X_o. Their matched signed opto effect would be

    E(c) = DeltaO/(V+P+G) - DeltaX*P/((V+G)*(V+P+G))
    E(c)-E(0) = -DeltaO*V/((V+P+G)*(P+G))
                -DeltaX*P/((V+G)*(V+P+G)).

Thus DeltaO>=0 and congruent DeltaX>=0 force nonpositive modulation.
Incongruent DeltaX<0 makes the second term positive, permitting reversal.
Minimal sufficient assumptions for this theorem are positive denominators;
nonnegative V/P; C0 visual numerator/pool zero; fixed DeltaO and P between C0
and C40; additive visual/opto numerators; identical opto-aligned/opto-orthogonal denominators
within each arm; and aligned numerator selectivity at C40. Neither symmetry
between O0/O90 nor a specific SF/phase distribution is required. Monotonicity
at every intermediate contrast is not required to compare these two endpoints.

The saved denominator audit rejects the identical-opto-aligned/opto-orthogonal assumption
for every one of the eight frozen paths. Aligned selectivity alone is therefore
not a proof for the exact code. The following channel-specific identity is exact.

## Exact loss identity and required ordering
For each feature (and also each separate class/phase), write

    M_i = Delta_i(C40)-Delta_i(C0)
        = -O_i*V_i/((V_i+P_i+G)*(P_i+G))
          -X_i*P_i/((V_i+G)*(V_i+P_i+G))
        = -L_direct,i - L_visual,i.

Every term is nonnegative before the minus sign, so every feature's matched
modulation is nonpositive. This proves net attenuation, but does not by itself
prove the signed difference. Since O_opponent=0, the target-aligned result is

    M_signed = -mean(L_direct,target) - mean(L_visual,target)
               +mean(L_visual,opponent).

The minimum additional condition for nonpositive signed modulation is that
opponent visual loss not exceed the sum of the two target losses in this fixed
readout. A stronger sufficient condition is L_visual,target>=L_visual,opponent
pointwise, with nonnegative readout weights. That stronger pointwise condition
is not assumed across every numerical tail or every unobserved separate phase.

Why the frozen congruent marginal satisfies the relevant ordering:
- Target-only input and the fixed positive angular kernel
  w(theta)=1+2*exp(-distance(theta)^2/(2*20^2)) imply
  Q_target=kappa*Q_opponent, kappa=2.9997596274768354.
- The same positive kernel bounds V_target<=kappa*V_opponent. Thus the fraction
  of baseline activity removed by opto, lambda=P/(V+P+G), is at least as large
  at the target as at the opponent.
- Congruent baseline target activity exceeds opponent activity throughout the
  directly recruited support; minimum differences are .0170692/.0142010 for
  V0/O0 and V90/O90. Therefore the route suppresses the strongly driven target,
  while the direct target increment is also diluted.
- There are 160 off-drive SF8 exceptions per congruent condition; their opto
  pool is <=7.7e-17 of peak. They are retained, not masked. The previously
  validated complete-domain certificate covers all features, including tails.
  For M_signed=-g*H, certified H lower bounds are .003397126 and .003395249
  over g=[0,1.0436616252684185], eta=[0,10]. Equality at g=0 is allowed.

Thus this is a case-specific frozen-encoder exclusion, not a universal theorem
about divisive normalization. Fixed RF tuning/recruitment and the fixed positive
class/phase mixture and spatial/SF readout enter its proof. No exact rotational
O0/O90 symmetry is needed. Scalar orientation-independent gain alone is not the
obstruction: any fixed target-only nonnegative profile at eta=0 retains the
nonpositive signed constraint.

## Numerical decomposition
Loss columns are positive magnitudes. Signed = -direct - target + opponent.
All table values are raw MODEL units multiplied by 1000, not empirical dF/F.

| State | V/T | Direct target loss | Target visual loss | Opponent rescue | Signed modulation | Net modulation |
|---|---|---:|---:|---:|---:|---:|
| Reference | 0/0 | 0.461631 | 0.759665 | 0.013148 | -1.208148 | -0.252547 |
| Reference | 0/90 | 0.260616 | 0.038840 | 0.255892 | -0.043564 | -0.137013 |
| Reference | 90/0 | 0.260532 | 0.038757 | 0.255707 | -0.043582 | -0.136972 |
| Reference | 90/90 | 0.461428 | 0.759114 | 0.013117 | -1.207424 | -0.252428 |
| Joint fit | 0/0 | 0.691048 | 0.000000 | 0.000000 | -0.691048 | -0.057587 |
| Joint fit | 0/90 | 0.391352 | 0.000000 | 0.000000 | -0.391352 | -0.032613 |
| Joint fit | 90/0 | 0.391227 | 0.000000 | 0.000000 | -0.391227 | -0.032602 |
| Joint fit | 90/90 | 0.690749 | 0.000000 | 0.000000 | -0.690749 | -0.057562 |

At Reference, the incongruent opponent rescue is about .000256 versus target visual
loss .000039. Direct loss about .000261 leaves a small negative signed mean
about -.0000436. There is a real positive local budget: 73.41%/73.57% of
spatial-SF elements and 90.63%/90.62% of SF-averaged spatial positions are
positive (>1e-15) for V0/O90 and V90/O0. Their positive signed masses are
.00008564/.00008546; negative masses -.00012920/-.00012904 dominate the mean.
This contrasts with congruent paths: all SF means are negative with no resolved
positive spatial/SF patches after the exact class/phase marginal.

At eta=0 (Joint fit), L_visual=0 in every class/phase. Opponent modulation is zero and
M_signed=12*M_net for all four conditions. The matched opto modulation is then
class/phase independent, regardless of their different visual responses.
Incongruent positivity is permitted when eta>0 and the opponent rescue dominates;
it is not present at either frozen Reference or Joint fit. The accepted grid found incongruent
positivity at 4219/4217 of 10201 points; it was not rerun here.

The CSV summary explicitly retains opto-aligned/opto-orthogonal, signed, and net matched
effects at C0 and C40 as well as their modulation. Traces separately report
visual/opto/combined numerators, visual/opto pools, denominator, opto-aligned/opto-orthogonal
populations, and net response. 32 state rows and 1536 SF/orientation rows are
available now. Full matched arrays have axes y,x,SF,orientation,case; case order
is recorded in januaryMechanismProvenance.json (do not assume visual-major order).

## Empirical interpretation and localization
This remains A+B, not simply a loss of information through averaging in the
congruent model output. Empirical net modulation is negative and target-aligned
continuous signed modulation positive in all four point estimates, while binary
opto-aligned/opto-orthogonal means usually both decline. Only V90/O0 currently resolves a
relative binary opto-aligned minus opto-orthogonal change. Fine orientation/spatial weighting
could matter empirically; a whole-target-column increase is not established.
The model provides no substantial hidden positive congruent spatial/SF budget at
Reference/Joint fit after class marginalization. The validated phase/class trace confirms positive simple-cell contributions in both
incongruent paths, outweighed by the complex population in the fixed aggregate.
No model-to-camera mapping, mask, decoder, or signed calibration was changed.
Model net has no dF/F calibration: compare signs and relative contrast dependence.

## Minimal candidate ranking (concepts only)
| Rank | Change / failed assumption relaxed | Net-negative and signed-positive? | Eventual parameters | January constraint |
|---|---|---|---|---|
| 1 | Opponent-directed contrast interaction; relax fixed target-peaked suppression routing | Additional opponent loss can increase signed redistribution and strengthen net attenuation; must not merely multiply eta=0 | 1 shared strength for a prespecified relative-orientation route/gate; +1 if shape is free | Direction and coarse localization; strength/kernel remain confounded |
| 2 | Differential visual-by-opto numerator interaction; relax strict additivity | Yes with opponent suppression or coupled redistribution; target-only facilitation cannot rescue Joint fit | 1 fixed coupled strength, or 2 if partition is free | Two contrasts cannot identify a free contrast function or distinguish uniquely from normalization |
| 3 | Spatially specific opponent interaction; relax fixed interaction geometry | Yes in principle; simply reweighting current congruent spatial/SF output is insufficient | 1 strength with independently fixed radius; 2 if radius is free | Native maps inform localization; quantitative cross-grid mapping remains unresolved |
| 4 | Contrast-dependent feature recruitment/gain; relax fixed feature allocation | Target-only change fails Joint fit net-/signed+; requires a paired opponent/other-feature effect | At least 1–2, depending on fixed feature rule | Current single task SF/two contrasts do not identify free SF/phase/class redistribution |

Normalization is already feature/spatial local. A useful extension must change
its differential routing or the input interaction; merely calling it local adds
nothing. No candidate was implemented, fitted, or selected using empirical magnitudes.


## Completed phase/class runtime validation

The user-reported unchanged MATLAB run produced 8 cases, 160 state rows and 7680 feature
rows. Coefficient error 2.1176e-22; observer error 3.3307e-16; frozen prediction error
1.7889e-16; matched identity error 1.5127e-15. Input hashes unchanged; no architecture change;
no fit. CSV weighted-marginal reconciliation independently passes below 1e-12.

All four Reference simple phases are signed-positive in both incongruent paths, whereas
the complex component is negative and has weight 0.7. Joint-fit phase/class rows coincide
within numerical precision and have no opto-orthogonal rescue. The encoder already contains
local differential redistribution; the candidate ranking above is conceptual, not a conclusion
that an entirely new opponent-specific circuit is required. The bridge must precede that decision.

10/10 saved-data tests were already validated and were not rerun merely for reassurance.
Class/phase output files and classPhaseValidation.json accompany the checkpoint. Historical
raw tables/figure retain legacy names for reproducibility; new bridge presentations use the
visual-referenced vocabulary defined above. No pending phase/class MATLAB command remains.
