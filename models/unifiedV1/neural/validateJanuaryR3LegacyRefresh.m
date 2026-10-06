function result=validateJanuaryR3LegacyRefresh(outputDir)
%VALIDATEJANUARYR3LEGACYREFRESH Supplementary sensitivity milestone; no decoder or checkpoint.
neural=fileparts(mfilename('fullpath')); oldPath=path;
restore=onCleanup(@() path(oldPath)); addpath(neural,fileparts(neural));
if nargin<1
    repo=fileparts(fileparts(fileparts(neural)));
    outputDir=fullfile(repo,'outputs','unifiedV1Phase','r3-legacy-calibration-sensitivity');
end
if ~exist(outputDir,'dir'), mkdir(outputDir); end
assert(~exist(fullfile(outputDir,'januaryNeuralFit.mat'),'file'), ...
    'unifiedV1:neural:R3OutputExists','Preserve prior refresh result; use a new output directory.');
diary(fullfile(outputDir,'r3RefreshRuntime.txt')); stopDiary=onCleanup(@() diary('off'));
transcript=evalc('tests=runtests(fullfile(neural,''tests'',''testJanuaryR3LegacyRefresh.m''));');
disp(transcript);
fid=fopen(fullfile(outputDir,'r3RefreshValidation.txt'),'w'); assert(fid>=0);
closeFile=onCleanup(@() fclose(fid));
fprintf(fid,'MATLAB %s\nNew adapter tests %d/%d passed\n%s', ...
    version,nnz([tests.Passed]),numel(tests),transcript); clear closeFile
assert(all([tests.Passed]),'unifiedV1:neural:R3Tests','R3 adapter tests must pass before fitting.');
result=runJanuaryNeuralFit(outputDir,struct('TargetRunID','20240126R3'));
assert(result.RefreshProvenance.ProvenanceChecksPassed && ...
    isequal(result.Fit.Bounds,[0 0;result.FrozenFullParameters(8) 10]));
loaded=load(result.RefreshProvenance.OldFitFile,'result'); old=loaded.result;
assert(isequal(result.Fit.N0Parameters,old.Fit.N0Parameters) && ...
    isequal(result.Fit.Bounds,old.Fit.Bounds) && ...
    isequaln(result.CalibrationFrozen,old.CalibrationFrozen) && ...
    isequal(result.FrozenFullParameters,old.FrozenFullParameters));
% Compare old parameter states ON R3 using the same new covariance as R3 fits.
loaded=load(old.Options.CalibrationFile,'result'); calibrated=loaded.result;
loaded=load(old.Options.LinkageFile,'result'); linkage=loaded.result;
[evaluate,~]=makeJanuaryNeuralEvaluator(calibrated,linkage);
comparison=table();
for m=1:4
    prediction=evaluate(old.Fit.Models(m).Parameters);
    residual=prediction-result.Bootstrap.Summary.EmpiricalDelta;
    d=describeJanuaryPairs(result.Bootstrap.Summary.EmpiricalDelta,prediction);
    comparison=[comparison;table(result.Metrics.Model(m),old.Metrics.gOpto1(m), ...
        old.Metrics.etaNorm(m),result.Metrics.gOpto1(m),result.Metrics.etaNorm(m), ...
        old.Metrics.Objective(m),result.Metrics.Objective(m), ...
        sum((result.Bootstrap.Cholesky\residual).^2),old.Metrics.RMSE(m), ...
        result.Metrics.RMSE(m),d.RMSE,old.Metrics.SSE(m),result.Metrics.SSE(m), ...
        'VariableNames',{'Model','R4gOpto1','R4etaNorm','R3gOpto1','R3etaNorm', ...
        'R4OwnObjective','R3OwnObjective','R4StateOnR3Objective','R4RMSE', ...
        'R3RMSE','R4StateOnR3RMSE','R4SSE','R3SSE'})]; %#ok<AGROW>
end
repo=fileparts(fileparts(fileparts(neural)));
canonical=fullfile(repo,'outputs','unifiedV1Phase','january-r3-canonical');
diagnosticFile=fullfile(canonical,'januaryBridgeInteraction.csv');
empirical=readtable(diagnosticFile);
empirical=empirical(strcmp(empirical.ROI,'SNR'),:);
assert(height(empirical)==4);
interaction=table();
for m=1:4
    t=result.Predictions(result.Predictions.Model==result.Metrics.Model(m),:);
    for j=1:4
        v=empirical.VisualOrientation(j); target=string(sprintf('T%d',empirical.OptoOrientation(j)));
        high=t.Contrast==40 & t.VisualOrientation==v & t.Target==target;
        low=t.Contrast==0 & t.Target==target;
        assert(nnz(high)==1 && nnz(low)==2 && abs(diff(t.Prediction(low)))<1e-12);
        model=(2*(empirical.OptoOrientation(j)==90)-1)* ...
            (t.Prediction(high)-mean(t.Prediction(low)));
        interaction=[interaction;table(result.Metrics.Model(m),v,empirical.OptoOrientation(j), ...
            model,empirical.SignedOptoAlignedEstimate(j),empirical.SignedOptoAlignedCI95Low(j), ...
            empirical.SignedOptoAlignedCI95High(j), ...
            'VariableNames',{'Model','VisualOrientation','OptoOrientation', ...
            'ModelSignedOptoAlignedInteraction','EmpiricalSignedOptoAlignedInteraction', ...
            'EmpiricalCI95Low','EmpiricalCI95High'})]; %#ok<AGROW>
    end
end
result.R4Comparison=comparison;
result.PostFitDiagnostics=struct('EmpiricalInteraction',empirical, ...
    'ModelSignedInteraction',interaction,'SourceFile',diagnosticFile, ...
    'R3VersusR4',readtable(fullfile(canonical,'r3VsR4Modulation.csv')), ...
    'Use','Diagnostic only; no net model-to-dF/F mapping, calibration or objective.', ...
    'Pooling','Accepted physical C0 pooling used only here; original eight distinct saved conditions used in the fit.', ...
    'Uncertainty','Accepted diagnostic bootstrap is separate from the legacy fitting seed convention.');
result.R4Identifiability=old.Identifiability;
result.ComparisonLimit='Own-objective values use different target covariance; R4StateOnR3Objective provides the common-R3 covariance comparison. No AIC/BIC or parameter bootstrap was added.';
result.PreferredFrozenState=[];
result.CanonicalDonorEligible=false;
result.CanonicalRefreshStatus='Proper Cluster-2 R3 refresh blocked by calibration provenance';
result.StateRole='Legacy Cluster-1-calibration R3 sensitivity states';
result.RuntimeValidation=struct('TestsPassed',nnz([tests.Passed]),'TestsTotal',numel(tests), ...
    'ProvenanceChecksPassed',true,'MATLABVersion',version,'R2018bRuntimeProven',false);
writetable(comparison,fullfile(outputDir,'r3VersusR4FitMetrics.csv'));
writetable(empirical,fullfile(outputDir,'r3EmpiricalPostFitDiagnostics.csv'));
writetable(interaction,fullfile(outputDir,'r3ModelSignedInteractionDiagnostics.csv'));
writetable(result.PostFitDiagnostics.R3VersusR4,fullfile(outputDir,'r3VersusR4PostFitDiagnostics.csv'));
save(fullfile(outputDir,'januaryNeuralFit.mat'),'result','-v7.3');
fprintf('Legacy-calibration R3 sensitivity complete; review supplementary results. Canonical donor selection remains blocked. No checkpoint/tag.\n');
disp(comparison); disp(interaction); disp(result.Identifiability);
end
