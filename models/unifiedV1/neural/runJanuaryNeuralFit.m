function result=runJanuaryNeuralFit(outputDir,options)
%RUNJANUARYNEURALFIT First neural-only fit; frozen baseline units and decoders.
if nargin<2, options=struct(); end
neural=fileparts(mfilename('fullpath'));
oldPath=path; restore=onCleanup(@() path(oldPath)); addpath(neural,fileparts(neural));
prior='C:/Users/pt8363/.codex/visualizations/2026/10/02/01a0ff05-f273-7de3-8f87-0564f8116101';
defaults=struct('CalibrationFile',fullfile(prior,'january-calibrated-opto','januaryCalibratedOpto.mat'), ...
    'LinkageFile',fullfile(prior,'january-linkage','januaryOptoLinkage.mat'), ...
    'Replicates',5000,'Seed',4172603,'GridCount',25,'TargetRunID','20240126R4');
names=fieldnames(options);
for k=1:numel(names)
    assert(isfield(defaults,names{k}),'Unknown neural fit option: %s',names{k});
    defaults.(names{k})=options.(names{k});
end
options=defaults;
if ~exist(outputDir,'dir'), mkdir(outputDir); end
loaded=load(options.CalibrationFile,'result'); calibrated=loaded.result;
loaded=load(options.LinkageFile,'result'); linkage=loaded.result; clear loaded
assert(any(strcmp(options.TargetRunID,{'20240126R4','20240126R3'})), ...
    'unifiedV1:neural:TargetRun','Only the original R4 or controlled R3 substitution is supported.');
refreshProvenance=struct();
if strcmp(options.TargetRunID,'20240126R3')
    [calibrated,linkage,refreshProvenance]=prepareJanuaryR3LegacyFit(calibrated,linkage,options);
    writetable(refreshProvenance.SourceHashes,fullfile(outputDir,'r3RefreshSourceHashes.csv'));
    writetable(refreshProvenance.Observations,fullfile(outputDir,'r3RefreshObservations.csv'));
    save(fullfile(outputDir,'r3RefreshInputs.mat'),'calibrated','linkage','refreshProvenance','-v7.3');
end
assert(abs(calibrated.Calibration.Intercept-0.00021244563475114026)<1e-15 && ...
    abs(calibrated.Calibration.Slope-0.028151331512432903)<1e-14, ...
    'unifiedV1:neural:FrozenCalibration','Expected already validated January affine calibration; no refitting.');
assert(isequal(calibrated.Comparison.EmpiricalDelta,linkage.EmpiricalMatchedDifferences.EmpiricalDelta));
[evalModel,details]=makeJanuaryNeuralEvaluator(calibrated,linkage);
if strcmp(options.TargetRunID,'20240126R3')
    details.TargetRunID=options.TargetRunID;
    details.PointIdentities.TargetRunID=repmat("20240126R3",8,1);
    details.PointIdentities.OptoCondition=details.PointIdentities.R4Condition;
end
donor=calibrated.FrozenParameterSource; n0=[donor.Parameters.gOpto donor.Parameters.etaNorm];
checkpoint=load(calibrated.CheckpointContext.CheckpointFile,'result');
cfg=checkpoint.result.config; fixed=donor.FullFrozenParameters; clear checkpoint
p=buildUnifiedV1Params();
% Production Phase V1 overrides generic gOptoBounds with cfg.GOptoBounds.
% The historical g1<=g2<=g3 constraint remains valid with g2/g3 frozen.
assert(fixed(8)<=fixed(9) && isequal(n0,[fixed(7) fixed(10)]));
bounds=[cfg.GOptoBounds(1) p.etaNormBounds(1); ...
    min(cfg.GOptoBounds(2),fixed(8)) p.etaNormBounds(2)];
assert(all(n0>=bounds(1,:) & n0<=bounds(2,:)));
n0Prediction=evalModel(n0);
assert(max(abs(n0Prediction-calibrated.Comparison.CalibratedModelDelta))<1e-12, ...
    'unifiedV1:neural:N0Reproduction','Evaluator must reproduce accepted checkpoint deltas.');
fprintf('N0 gOpto1=%.17g etaNorm=%.17g; g2=%.17g g3=%.17g frozen.\n',n0,fixed(8:9));
fprintf('Bootstrap %d replicates, seed %d, saved-valid condition trials.\n',options.Replicates,options.Seed);
boot=bootstrapJanuaryNeuralDeltas(linkage,options.Replicates,options.Seed);
if strcmp(options.TargetRunID,'20240126R3')
    boot.Summary.TargetRunID=repmat("20240126R3",8,1);
    boot.Summary.OptoCondition=boot.Summary.R4Condition;
    boot.Summary.StateRole=repmat("Legacy Cluster-1-calibration R3 sensitivity states",8,1);
end
writetable(boot.Summary,fullfile(outputDir,'januaryNeuralUncertainty.csv'));
save(fullfile(outputDir,'januaryNeuralBootstrap.mat'),'boot','options','-v7.3');
fprintf('Objective: %s\n%s\nCovariance condition number %.9g\n', ...
    boot.Objective,boot.WeightingReason,boot.CovarianceConditionNumber);
fit=fitJanuaryNestedModels(evalModel,boot.Summary.EmpiricalDelta,boot.Cholesky,n0,bounds,options.GridCount);
metrics=table(); predictions=table(); starts=table(); ratios=table();
for m=1:4
    model=fit.Models(m); d=describeJanuaryPairs(boot.Summary.EmpiricalDelta,model.Prediction);
    row=[table(model.Model,model.Parameters(1),model.Parameters(2),model.Objective,model.SSE, ...
        model.BestExitFlag,model.BoundHits(1),model.BoundHits(2),model.Status, ...
        'VariableNames',{'Model','gOpto1','etaNorm','Objective','SSE','BestExitFlag', ...
        'GainBoundHit','EtaBoundHit','Status'}) struct2table(d)];
    % Count zeros as sign mismatches in the primary eight-point proportion.
    row.SignAgreementAll8=mean(sign(model.Prediction)==sign(boot.Summary.EmpiricalDelta));
    metrics=[metrics;row]; %#ok<AGROW>
    t=boot.Summary;
    t.Model=repmat(model.Model,8,1); t.Prediction=model.Prediction;
    t.Residual=model.Prediction-t.EmpiricalDelta;
    t.WhitenedResidual=boot.Cholesky\t.Residual;
    predictions=[predictions;t]; %#ok<AGROW>
    if ~isempty(model.Starts)
        s=model.Starts; s.Model=repmat(model.Model,height(s),1); starts=[starts;s]; %#ok<AGROW>
    end
    for ort=[0 90]
        for target=["T0","T90"]
            low=find(t.VisualOrientation==ort & t.Target==target & t.Contrast==0);
            high=find(t.VisualOrientation==ort & t.Target==target & t.Contrast==40);
            assert(isscalar(low) && isscalar(high));
            empirical=ratio(t.EmpiricalDelta(high),t.EmpiricalDelta(low));
            predicted=ratio(model.Prediction(high),model.Prediction(low));
            draws=abs(boot.Deltas(:,high)./boot.Deltas(:,low));
            finite=draws(isfinite(draws)); finite=sort(finite);
            ci=[NaN NaN];
            if numel(finite)==options.Replicates
                ci=[quantileSorted(finite,.025) quantileSorted(finite,.975)];
            end
            denominatorCrossesZero=t.CI95Low(low)<=0 && t.CI95High(low)>=0;
            ratios=[ratios;table(model.Model,ort,target,empirical,predicted,ci(1),ci(2), ...
                denominatorCrossesZero,'VariableNames',{'Model','VisualOrientation','Target', ...
                'EmpiricalMagnitude40Over0','ModelMagnitude40Over0','BootstrapRatioLow', ...
                'BootstrapRatioHigh','BaselineEffectCIContainsZero'})]; %#ok<AGROW>
        end
    end
end
identifiability=identify(evalModel,fit,boot);
if strcmp(options.TargetRunID,'20240126R3')
    stateRole="Legacy Cluster-1-calibration R3 sensitivity states";
    metrics.StateRole=repmat(stateRole,height(metrics),1);
    predictions.StateRole=repmat(stateRole,height(predictions),1);
    for m=1:4, fit.Models(m).StateRole=stateRole; end
end
result=struct('Options',options,'CalibrationFrozen',calibrated.Calibration, ...
    'FrozenContext',details,'Fit',fit,'Bootstrap',boot,'Metrics',metrics, ...
    'Predictions',predictions,'ContrastRatios',ratios,'OptimizationStarts',starts, ...
    'Identifiability',identifiability, ...
    'FrozenFullParameters',fixed,'BoundsSource', ...
    'Saved Phase V1 cfg.GOptoBounds intersect gOpto1<=frozen gOpto2; buildUnifiedV1Params.etaNormBounds.', ...
    'Status','Neural-only nested fits executed; review residual/ratio figures before scientific decision.', ...
    'UncertaintyLimit','Trial sampling conditional on fixed maps/calibration; no calibration/drift uncertainty or likelihood-ratio confidence claim.');
result.TargetRunID=options.TargetRunID;
result.RefreshProvenance=refreshProvenance;
if strcmp(options.TargetRunID,'20240126R3')
    result.StateRole=stateRole;
    result.CanonicalDonorEligible=false;
    result.CanonicalRefreshStatus=refreshProvenance.CanonicalRefreshStatus;
    result.Status='Supplementary legacy-calibration R3 sensitivity; never a canonical upstream donor.';
end
save(fullfile(outputDir,'januaryNeuralFit.mat'),'result','-v7.3');
writetable(metrics,fullfile(outputDir,'januaryNeuralFitMetrics.csv'));
writetable(predictions,fullfile(outputDir,'januaryNeuralFitPredictions.csv'));
writetable(starts,fullfile(outputDir,'januaryNeuralFitStarts.csv'));
writetable(ratios,fullfile(outputDir,'januaryNeuralFitContrastRatios.csv'));
writetable(fit.GProfile,fullfile(outputDir,'januaryNeuralGainProfile.csv'));
writetable(fit.EtaProfile,fullfile(outputDir,'januaryNeuralEtaProfile.csv'));
writetable(fit.ProfileStarts,fullfile(outputDir,'januaryNeuralProfileStarts.csv'));
result.Figures=plotJanuaryNeuralFit(result,outputDir);
save(fullfile(outputDir,'januaryNeuralFit.mat'),'result','-v7.3');
fid=fopen(fullfile(outputDir,'januaryNeuralFitReport.txt'),'w'); assert(fid>=0);
closeFile=onCleanup(@() fclose(fid));
fprintf(fid,'January N0-N3 neural fits; target %s; MATLAB %s\n',options.TargetRunID,version);
if strcmp(options.TargetRunID,'20240126R3')
    fprintf(fid,'%s\n%s\nCanonicalDonorEligible=false; %s.\n', ...
        refreshProvenance.Question,refreshProvenance.StateRole,refreshProvenance.CanonicalRefreshStatus);
    fprintf(fid,'Legacy R4Condition slot denotes R3; see TargetRunID and OptoCondition. Net/pooled signed interaction diagnostics are outside the objective.\n');
end
fprintf(fid,'Frozen a=%.17g b=%.17g; intercept cancels in all deltas.\n', ...
    calibrated.Calibration.Intercept,calibrated.Calibration.Slope);
fprintf(fid,'Bootstrap %d, seed %d (%s).\nObjective: %s\n%s\n', ...
    boot.Replicates,boot.Seed,boot.Generator,boot.Objective,boot.WeightingReason);
fprintf(fid,'Allowed gain [%.17g %.17g]; eta [%.17g %.17g]; g2=%.17g g3=%.17g frozen.\n', ...
    bounds(:,1),bounds(:,2),fixed(8:9));
for m=1:4
    fprintf(fid,'%s g=%.17g eta=%.17g objective=%.17g SSE=%.17g RMSE=%.17g MAE=%.17g Pearson=%.9g Spearman=%.9g signs=%g/8 exit=%g\n', ...
        metrics.Model(m),metrics.gOpto1(m),metrics.etaNorm(m),metrics.Objective(m), ...
        metrics.SSE(m),metrics.RMSE(m),metrics.MAE(m),metrics.Pearson(m),metrics.Spearman(m), ...
        8*metrics.SignAgreementAll8(m),metrics.BestExitFlag(m));
end
fprintf(fid,'Descriptive near-minimum contour increment %.9g: %s\n',identifiability.Increment,identifiability.ContourMeaning);
fprintf(fid,'Gain profile span [%.9g %.9g] (%g of allowed transformed width); eta span [%.9g %.9g] (%g of allowed width).\n', ...
    identifiability.GainRange,identifiability.GainFraction,identifiability.EtaRange,identifiability.EtaFraction);
fprintf(fid,'Weighted, unit-coordinate Jacobian singular values %.9g %.9g; condition %.9g; normalized sensitivity-column cosine %.9g.\n', ...
    identifiability.SingularValues,identifiability.JacobianCondition,identifiability.SensitivityCosine);
fprintf(fid,'Assessment: %s\n',identifiability.Assessment);
fprintf(fid,'N3 mean residual contrast0=%.9g, contrast40=%.9g; mean magnitude residual contrast0=%.9g, contrast40=%.9g.\n', ...
    identifiability.ResidualContrast0,identifiability.ResidualContrast40, ...
    identifiability.MagnitudeResidualContrast0,identifiability.MagnitudeResidualContrast40);
fprintf(fid,'Scientific decision requires reviewing eight individual residuals, four ratios and parameter profiles; correlations alone are insufficient.\n');
fprintf(fid,'No target potency, visual encoder, spread, decoder, cluster2/3, calibration or source-data change; no architecture expansion.\n');
clear closeFile
disp(boot.Summary); disp(metrics); disp(ratios); disp(identifiability);
fprintf('Review outputs: %s\n',outputDir);
end

function id=identify(evaluate,fit,boot)
opt=fit.Models(4).Parameters; bound=fit.Bounds;
lo=[log1p(bound(1,1)) bound(1,2)]; hi=[log1p(bound(2,1)) bound(2,2)];
u=([log1p(opt(1)) opt(2)]-lo)./(hi-lo); J=zeros(8,2);
for k=1:2
    left=u; right=u; left(k)=max(0,u(k)-1e-4); right(k)=min(1,u(k)+1e-4);
    pl=[expm1(lo(1)+left(1)*(hi(1)-lo(1))) lo(2)+left(2)*(hi(2)-lo(2))];
    pr=[expm1(lo(1)+right(1)*(hi(1)-lo(1))) lo(2)+right(2)*(hi(2)-lo(2))];
    J(:,k)=boot.Cholesky\((evaluate(pr)-evaluate(pl))/(right(k)-left(k)));
end
s=svd(J); cosine=abs(J(:,1)'*J(:,2))/(norm(J(:,1))*norm(J(:,2)));
best=fit.Models(4).Objective;
if boot.UseUncertaintyWeighting
    increment=5.991; meaning='Delta quadratic=5.991 descriptive Gaussian reference, conditional on estimated covariance; NOT a calibrated confidence region.';
else
    increment=max(.05*best,1e-20); meaning='Within 5% of best SSE (descriptive numerical valley, not a confidence interval).';
end
g=fit.GProfile.gOpto1(fit.GProfile.Objective<=best+increment);
e=fit.EtaProfile.etaNorm(fit.EtaProfile.Objective<=best+increment);
gr=[min(g) max(g)]; er=[min(e) max(e)];
gf=(log1p(gr(2))-log1p(gr(1)))/(hi(1)-lo(1));
ef=diff(er)/(hi(2)-lo(2));
condition=s(1)/s(2);
if gf>.25 || ef>.25 || condition>100 || cosine>.99
    assessment='Broad valley/ridge or near-collinear sensitivities; separate identification is unsupported.';
elseif any(fit.Models(4).BoundHits)
    assessment='Boundary optimum; report one-sided domain constraint, not separate interior identification.';
else
    assessment='Compact in sampled/refined profiles and locally separated sensitivities, conditional on the allowed domain and frozen observation model.';
end
residual=fit.Models(4).Prediction-boot.Summary.EmpiricalDelta;
mag=abs(fit.Models(4).Prediction)-abs(boot.Summary.EmpiricalDelta);
c=boot.Summary.Contrast;
id=struct('Increment',increment,'ContourMeaning',meaning, ...
    'GainRange',gr,'EtaRange',er,'GainFraction',gf,'EtaFraction',ef, ...
    'SingularValues',s','JacobianCondition',condition,'SensitivityCosine',cosine, ...
    'WeightedUnitJacobian',J,'Assessment',assessment, ...
    'ProfileResolutionWarning','Ranges are sampled profile envelopes, not interpolated CI endpoints; inspect saved curves and domain edges.', ...
    'ResidualContrast0',mean(residual(c==0)),'ResidualContrast40',mean(residual(c==40)), ...
    'MagnitudeResidualContrast0',mean(mag(c==0)),'MagnitudeResidualContrast40',mean(mag(c==40)));
end
function y=ratio(high,low)
y=NaN; if low~=0, y=abs(high/low); end
end
function q=quantileSorted(x,p)
pos=1+(numel(x)-1)*p; a=floor(pos); b=ceil(pos); q=x(a)+(pos-a)*(x(b)-x(a));
end
