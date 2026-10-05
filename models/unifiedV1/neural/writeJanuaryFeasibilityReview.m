function writeJanuaryFeasibilityReview(result,outputDir)
%WRITEJANUARYFEASIBILITYREVIEW Report actual counts/certificates, never assume a verdict.
s=result.Sweep; c=s.Certificate;
fid=fopen(fullfile(outputDir,'JANUARY_FEASIBILITY_RESULTS.md'),'w'); assert(fid>=0);
cleanup=onCleanup(@() fclose(fid));
fprintf(fid,'# Existing-architecture feasibility — numerical review\n\n');
fprintf(fid,'Deterministic %dx%d uniform physical grid, %d points including %d zero-gain points.\n', ...
    s.GridCount,s.GridCount,s.TotalGridPoints,s.ZeroGainPoints);
fprintf(fid,'Bounds: gOpto1 [%.17g,%.17g]; etaNorm [%.17g,%.17g]. Loaded from accepted N3 Fit.Bounds.\n\n',s.Bounds(:,1),s.Bounds(:,2));
fprintf(fid,'No fitting or empirical-magnitude parameter selection. All encoder/decoder/calibration/recruitment settings frozen.\n');
fprintf(fid,'Net units have no empirical dF/F calibration; interpret signs and relative contrast dependence only.\n\n');
fprintf(fid,'Criterion | Count | Fraction of entire grid | Fraction of positive-g grid\n---|---:|---:|---:\n');
for k=1:height(s.Summary)
    fprintf(fid,'%s | %d | %.12g | %.12g\n',char(s.Summary.Criterion(k)), ...
        s.Summary.Count(k),s.Summary.FractionAllGrid(k),s.Summary.FractionPositiveGain(k));
end
fprintf(fid,'\nCondition | Signed-positive points | Fraction | Domain nonpositive certificate | Minimum H bound\n---|---:|---:|---|---:\n');
for k=1:4
    fprintf(fid,'%s | %d | %.12g | %d | %.17g\n',char(result.ConditionSummary.Condition(k)), ...
        result.ConditionSummary.SignedPositiveCount(k),result.ConditionSummary.SignedPositiveFraction(k), ...
        c.ConditionNonpositiveOverDomain(k),c.MinimumLowerBound(k));
end
fprintf(fid,'\nCombined signed nonpositive domain certificate: %d; minimum bracket %.17g.\n', ...
    c.CombinedNonpositiveOverDomain,c.MinimumCombinedLowerBound);
fprintf(fid,'Certificate uses %d contiguous h intervals and positive-sum roundoff allowance gamma=%.17g.\n', ...
    c.Intervals,c.RoundoffAllowanceGamma);
fprintf(fid,'A failed bound is unresolved, not proof of feasibility. A successful bound covers the continuous box conditional on frozen encoder coefficients.\n\n');
if ~any(s.BothAll4)
    fprintf(fid,'No grid point reproduces all four empirical net-negative/signed-positive conditions.\n');
    if any(c.ConditionNonpositiveOverDomain)
        fprintf(fid,'At least one condition has a domain nonpositive certificate, excluding the full four-condition combination throughout the allowed continuous parameter box.\n');
    else
        fprintf(fid,'The finite grid alone does not exclude an unsampled region; the current domain certificate is unresolved for the four-condition combination.\n');
    end
else
    fprintf(fid,'A four-condition feasible grid region exists. Its ranges and normalized distances from N0/N3 are in januaryFeasibilityRanges.csv; no fitting performed.\n');
end
if ~any(s.CombinedBoth)
    fprintf(fid,'No grid point meets the weaker combined-mean net-negative/signed-positive criterion.\n');
    if c.CombinedNonpositiveOverDomain
        fprintf(fid,'The combined signed nonpositive domain certificate also excludes this weaker combination throughout the continuous box.\n');
    end
else
    fprintf(fid,'The weaker combined-mean feasible region exists; ranges/distances are reported separately from the all-four criterion.\n');
end
if ~any(s.BothAll4) && ~any(s.CombinedBoth)
    if any(c.ConditionNonpositiveOverDomain) && c.CombinedNonpositiveOverDomain
        fprintf(fid,'The grid and continuous-domain certificates establish that gain and shared eta cannot rescue the observed combination in the allowed box. The remaining mismatch concerns orientation/feature redistribution rather than generic net attenuation.\n');
    else
        fprintf(fid,'No tested grid point provides a gain/shared-eta rescue. A global impossibility conclusion beyond the grid requires the unresolved continuous-domain certificate(s).\n');
    end
    fprintf(fid,'Stop for scientific review; no architectural change authorized here.\n');
else
    fprintf(fid,'Stop for scientific review of the feasible region(s); no parameter fitting or architectural change.\n');
end
fprintf(fid,'\n## Exact algebra\n\n');
fprintf(fid,'At C40 let X be visual numerator, V visual normalization pool, D unit-g opto numerator, Q unit-(eta*g) opto pool, G=G50, h=g*eta.\n');
fprintf(fid,'C0 has X=V=0. Pointwise matched contrast modulation is\n');
fprintf(fid,'M=-g*D*V/((V+h*Q+G)*(h*Q+G))-h*X*Q/((V+G)*(V+h*Q+G))=-g*A(h)-h*B(h).\n');
fprintf(fid,'A,B are nonnegative. Net is their full-population mean, so M_net<=0; g=0 gives exactly0.\n');
fprintf(fid,'Target-aligned signed M is mean(target M)-mean(opponent M)=-g*[A_target-A_opponent+eta*(B_target-B_opponent)].\n');
fprintf(fid,'Existing target-only numerator makes A_opponent=0, but B_target-B_opponent is not algebraically forced positive.\n');
fprintf(fid,'Consequently shared divisive normalization alone does not prove every signed condition nonpositive; individual signed-positive regions, if present, must be reported.\n');
fprintf(fid,'Each target/opponent A and B term decreases with h. On [hL,hU], H is bounded below by\n');
fprintf(fid,'A_target(hU)-A_opponent(hL)+etaMax*min(B_target(hU)-B_opponent(hL),0), minus conservative roundoff allowance.\n');
fprintf(fid,'The combined bound averages target/opponent terms before applying min. Covering [0,gMax*etaMax] proves the corresponding signed result nonpositive for every positive g and allowed eta.\n');
fprintf(fid,'At eta0, signed target-aligned modulation=orientationCount*net modulation exactly.\n\n');
fprintf(fid,'New factorization reproduces accepted N0-N3 net/raw-signed results: max error %.17g.\n',max(result.FrozenStateReproductionMaxError(:)));
fprintf(fid,'Positive frozen signed slope %.17g does not alter feasibility signs and is never applied to net.\n',result.SignedCalibrationSlopeOnly);
fprintf(fid,'Source frozen MAT SHA256: %s\nSource original fit MAT SHA256: %s\n',result.SourceSHA256.Frozen,result.SourceSHA256.Fit);
end
