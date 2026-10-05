# Existing-architecture feasibility — RUNTIME VALIDATED

User scientific review complete; local checkpoint authorized. Do not fit or change model/decoder/calibration/
recruitment/tuning/fractions/architecture. Frozen-upstream CaseB milestone is
checkpointed at36fd2589281dfbad5f06e7e8c8f62c9baa152470, local annotated tag
unifiedV1Phase-frozen-upstream-case-b. No push.

## Scope fixed before evaluation
Same pooled-C0 definition, full-population net mean and target-aligned signed
observer as the validated frozen diagnostic. Visual gain=.01; fComplex=.7;
all RFs/pools/simpleScale/phases/opto drive templates remain unchanged.
Load exact bounds from accepted januaryNeuralFit.mat result.Fit.Bounds:
gOpto1[0,1.0436616252684185], etaNorm[0,10].
Prespecified101x101 uniform PHYSICAL-coordinate grid, inclusive endpoints:
10201points,101zero-gain boundary points,10100positive-gain points.
This is a feasibility scan, not a fit/objective surface. No empirical magnitudes
are used in computing, classifying or choosing parameter points.

Report strict inequalities for:
1. net negative in all4 conditions;
2. target-aligned signed positive in all4;
3. both in all4;
4. mean net negative and mean signed positive.
Counts/fractions use both the full grid and positive-gain denominator explicitly.
g=0 gives exactly0 effects and never qualifies as strict attenuation/increase.
Also report signed-positive counts percondition to avoid concealing partial
orientation-dependent positive regions.

Model net is UNCALIBRATED model activity; compare sign and relative contrast
dependence only, not its magnitude to empirical SNR dF/F.
Signed may use the frozen positive slope; never apply that slope to net.
No target-specific gain or new spatial/feature readout has been introduced.

## Exact algebra and signed-sign limitation
For each C40 visual condition, reuse the EXISTING encoder coefficients:
X=f*C*a^2+(1-f)*mean(S,phase)*a;
V=f*QC*a^2+(1-f)*QS*a;
D=unit-g target numerator; Q=unit-(g*eta) target normalization pool;
G=G50>0; h=g*eta; a=.004.
At physical C0, X=V=0.
Pointwise contrast modulation (matched patterned-minus-no-pattern at C40 minus
the same matched physical C0) equals:
M=-g*D*V/((V+h*Q+G)*(h*Q+G))
  -h*X*Q/((V+G)*(V+h*Q+G))=-g*A(h)-h*B(h).
All X,V,D,Q,A,B nonnegative. Thus the net mean is nonpositive throughout the
domain, strictly negative for positive g given these nonzero overlapping drives.
Consequently criterion1 is analytically10100/10201 (99.00990099%) for this grid;
the numerical sweep still computes every requested net value as a cross-check.

Target-aligned signed M=mean(target M)-mean(opponent M)
=-g*H(h,eta), where
H=A_target-A_opponent+eta*(B_target-B_opponent).
Existing numerator drive is target-only, so A_opponent=0. However the difference
B_target-B_opponent need not be nonnegative. Positivity of normalization terms
alone DOES NOT prove every signed condition nonpositive.
A synthetic counterexample verifies this algebraic point; it is not a proposed
encoder change or evidence of an actual feasible UnifiedV1 point.
At eta0, signed modulation=orientationCount*net modulation exactly.

## Continuous-domain exclusion bound
Each target/opponent A and B term decreases monotonically with h.
For h in [hL,hU], and eta in [0,etaMax],
H >= A_target(hU)-A_opponent(hL)
   + etaMax*min(B_target(hU)-B_opponent(hL),0).
The implementation subtracts a conservative floating-point allowance based on
the positive means and gamma_(channelElementCount+100).
For the combined statistic, average target/opponent terms BEFORE min.
Contiguous intervals cover [0,gMax*etaMax]. A nonnegative lower bound on every
interval proves the corresponding signed modulation nonpositive throughout the
continuous box, conditional on computed frozen encoder coefficients.
One certified condition suffices to exclude simultaneous signedpositive4/4.
A certified combined bound excludes the weaker combined-mean criterion.
A failed certificate means unresolved, not feasible.
A finite grid with zero hits alone is not a proof that arbitrarily narrow
unsampled regions are impossible; the certificate is reported separately.

## Implementation / efficiency
makeUpstreamContrastBasis reuses buildPhaseV1Encoder outputs; no second encoder.
upstreamContrastFactors computes exact A/B means and target/opponent components.
sweepUpstreamFeasibility reuses identical INTEGER products of the uniform grid
indices at h=gMax*etaMax*(i*j)/10000. No interpolation or empirical approximation.
The driver checks the NEW factorization against accepted runtime net/raw-signed
results for all N0-N3 states, absolute tolerance1e-12. It does not rerun their
unchanged tests or refit them.
Ranges and nearest normalized parameter-domain distances from N0/N3 are reported
only for actual feasible points; distances do not constitute fitting.
An empty ranges CSV contains headers only, never stale prior parameter ranges.

## Validation
Independent Python synthetic algebra checks:5/5pass, including exact matched
identity, net sign/zero-gain boundary, eta0 orientation-count identity, interval
bound interior coverage and signed-sign counterexample.
NEW MATLAB tests5/5PASS; ACTUAL101x101encoder sweep complete; reproductionerror2.5630539357557325e-16.
Validated counts: netnegative4/4=10100; signedpositive4/4=0; both4/4=0; combinednet-/signed+=0. CongruentV0T0/V90T90 and combined continuous-domain certificates PASS. Incongruentpositivecounts4219/4217 (41.3586903%/41.3390844%). Gain and sharedeta cannot rescue the full empirical sign combination within the allowed domain.
No repeated standalone MATLAB launch after the established startup stall.

Completed runtime command (do NOT rerun unchanged validated code):
addpath('\\172.17.49.6\data\users\PK\colStimPipeline\models\unifiedV1\neural'); f=validateJanuaryArchitectureFeasibility;

This runs5new focused MATLAB tests, then the new feasibility scan, accepted-state
reproduction check, domain certificates, figure and CSV/MAT review.
It never calls an optimizer, bootstrap, fitting objective or behavioral decoder.

## Saved validated outputs
Directory: outputs/unifiedV1Phase/architecture-feasibility/
januaryArchitectureFeasibility.mat — results, flags, provenance, overlays
januaryFeasibilityBasis.mat — saved existing frozen encoder coefficients
januaryFeasibilityGrid.csv — every point,4net/4rawsigned/4calibratedsigned,
combined means and4strict criterion flags
januaryFeasibilityCounts.csv — four counts/fractions
januaryFeasibilityConditions.csv — percondition positivity/margins/certificates
januaryFeasibilityCertificate.csv — lower bounds on every continuous h interval
januaryFeasibilityRanges.csv — actual ranges and distances, or headers-only
januaryArchitectureFeasibility.png/.fig — three feasibility panels with N0-N3
JANUARY_FEASIBILITY_RESULTS.md — actual numerical verdict and exact algebra
validation.json — tests/version/reproduction/counts/certificates

Stop for scientific review. If both all4 and combined criteria are empty, report
the orientation/feature redistribution mismatch and the limits of grid versus
domain proof. If a region exists, report ranges/distances without fitting to it.
