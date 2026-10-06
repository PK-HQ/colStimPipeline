# Held-out signed-calibration provenance audit

2026-10-05. **The accepted signed calibration is genuinely independent of R3 and R4 opto neural observations.** No replacement calibration is fitted in this milestone.

## Exact source and conditions

Accepted result: C:/Users/pt8363/.codex/visualizations/2026/10/02/01a0ff05-f273-7de3-8f87-0564f8116101/january-calibrated-opto/januaryCalibratedOpto.mat. The historical runner selects the first saved configured donor (Columnar upstream configuration, complex fraction0.70, saved Cluster1 visual gain) by configuration, not neural performance.

The calibration input is exclusively 20240126R2: condition1 blank, conditions2-6 V0 at0/6/9/11/40%, and conditions7-11 V90 at the same contrasts. Every condition has12 trials. All11 are retained once, unweighted; the blank and two nominal C0 groups remain separate in this historical calibration. These are valid no-opto observations. The baseline Dot projector filenames are background stimuli, not patterned opto. The separate R3/R4 matched-effect pool uses physically pooled C0 trials; this does not retroactively alter calibration.

The source calibrateJanuaryObservation rejects any non-R2 or opto-active row. runJanuaryCalibratedOpto evaluates baseline-only conditions, estimates and saves calibration, then freezes it before accessing linkage.EmpiricalMatchedDifferences. The saved numerical rows match that definition. Historical OLS reconstruction from the11 saved rows differs by only1.04e-17 from the accepted coefficients. Current R2 endpoint trial projections reproduce those calibration inputs exactly. No R3/R4 opto observations or residuals enter this reconstruction or choose a coefficient.

## Frozen coefficients, observable and units

P_data = a + b P_model

- a = **0.00021244563475114026 dF/F**.
- b = **0.028151331512432903 dF/F per raw model signed unit**.
- Model observable: spatial/SF mean of post-normalization preferred90 minus preferred0 activity, across all101x101 modeled positions, SF1/2/4/8, fixed complex fraction0.7 and equal four-phase simple mass. No behavioral decoder weights/noise enter it.
- Matched opto effect: Delta_predicted = b*(P_opto-P_baseline). The intercept cancels exactly. Alignment to O0 multiplies by-1; alignment to O90 by+1. C0 has no visual-referenced axis.
- The signed affine calibration does not apply to population-total/net or individual preferred channels/binary empirical columns. No independent net calibration is established; none is created here.

## Independence and its limits

Calibration and Reference neural predictions are held out from R3 opto neural data. The historical upstream donor was estimated from established behavioral data that include January blocks; this is not an all-modalities held-out experiment. Opto-gain fit/Normalization fit/Joint fit states were estimated from R4 neural data: their R4 scores are descriptive historical reproduction, not an independent R4 neural test. Their R11 predictions do not use R11 neural data. The primary R3 comparison uses the unchanged saved Cluster2 Reference donor, not a new fit of N0-N3.

## Visual-only transport diagnostic

Original Cluster1 baseline affine RMSE is0.000271775; LOCO baseline RMSE is0.000465431. Saved baseline-only LOCO slopes range0.022035635 to0.032954646; these are prespecified sensitivity coefficients, never selected using opto performance.

The saved Cluster2 donor changes visualGain from0.0100000024 to0.0284914350. With the same frozen affine coefficients its predictions for the same physical R2 baseline have RMSE **0.001480355**, about5.45 times the original baseline RMSE. This exposes a power-conditioned visual-response/calibration transport mismatch even without opto input. It does not identify whether the observation transfer or upstream visual gain representation is responsible. Re-estimating an R3-driven scale or selecting a better donor is prohibited and was not done.

R3 pooled-C0 signed predictions remain above both empirical intervals throughout the saved LOCO slope range: minimum predicted1.34841e-3 versus upper empirical limits1.23782e-3(O0) and1.28042e-3(O90). Thus ordinary leave-one-condition calibration sensitivity does not erase the conditional C0 failure. LOCO ranges are not formal calibration confidence intervals and do not resolve cross-power or cross-green observation transport.

## Machine-readable audit

calibrationProvenance.json records coefficients, run/condition definitions, reconstruction error, independence caveat and exact source hashes. calibrationInputAudit.csv preserves all11 historical numerical rows. baselineFrozenTransport.csv preserves predictions/residuals for every R2 calibration condition under both saved power cases. No new calibration/optimizer/decoder calculation was run; only historical coefficient verification and frozen forward arithmetic.
