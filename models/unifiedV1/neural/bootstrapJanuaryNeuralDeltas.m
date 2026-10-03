function boot=bootstrapJanuaryNeuralDeltas(linkage,nRep,seed)
%BOOTSTRAPJANUARYNEURALDELTAS Saved-valid condition trial bootstrap.
% Fixed linear map/projection commutes with averaging: cache each trial's
% validated projectNeuralConditions result, then reaverage sampled trials.
% No calibration uncertainty, registration uncertainty or cross-run drift.
validateattributes(nRep,{'numeric'},{'scalar','integer','>=',2000});
validateattributes(seed,{'numeric'},{'scalar','integer','nonnegative'});
t=linkage.EmpiricalMatchedDifferences;
assert(height(t)==8 && all(isfinite(t.EmpiricalDelta)));
stream=RandStream('mt19937ar','Seed',seed);
r2=linkage.Baseline; r4=linkage.R4Observation;
[base,bs,bt]=trialProjections(r2.Source,r2.TrialIndex,r2.ReferenceMap,r2.ReferenceMask, ...
    unique(t.R2Condition),r2.NormalizedProjection);
[opto,os,ot]=trialProjections(r4.Behavior.Source,r4.TrialIndex, ...
    r4.SessionReferenceMap,r4.SessionMask,unique(t.R4Condition),r4.DiagnosticProjection.Normalized);
draw2=cell(size(base)); draw4=cell(size(opto));
% Draw each unique condition ONCE per replicate: paired target comparisons
% share the same resampled baseline, preserving their bootstrap covariance.
for c=unique(t.R2Condition)'
    draw2{c}=mean(base{c}(randi(stream,numel(base{c}),numel(base{c}),nRep)),1)';
end
for c=unique(t.R4Condition)'
    draw4{c}=mean(opto{c}(randi(stream,numel(opto{c}),numel(opto{c}),nRep)),1)';
end
d=zeros(nRep,8);
for k=1:8
    bc=t.R2Condition(k); oc=t.R4Condition(k);
    assert(numel(base{bc})==t.BaselineTrialCount(k) && numel(opto{oc})==t.OptoTrialCount(k));
    d(:,k)=draw4{oc}-draw2{bc};
    assert(abs(mean(opto{oc})-mean(base{bc})-t.EmpiricalDelta(k))<1e-12, ...
        'unifiedV1:neural:BootstrapIdentity','Trial projections must reproduce saved empirical delta.');
end
summary=t(:,{'R4Condition','R2Condition','Target','VisualOrientation','Contrast', ...
    'EmpiricalDelta','BaselineTrialCount','OptoTrialCount'});
summary.PointID=(1:8)';
summary.BootstrapSE=std(d,0,1)';
sorted=sort(d,1);
summary.CI95Low=percentile(sorted,.025)';
summary.CI95High=percentile(sorted,.975)';
half=floor(nRep/2);
summary.SEHalfRatio=std(d(1:half,:),0,1)'./std(d(half+1:end,:),0,1)';
centered=d-mean(d,1); sd=std(d,1,1);
summary.BootstrapSkewness=(mean(centered.^3,1)./sd.^3)';
summary.BootstrapExcessKurtosis=(mean(centered.^4,1)./sd.^4-3)';
covariance=cov(d); eigenvalues=eig(covariance);
halfCovarianceDifference=norm(cov(d(1:half,:))-cov(d(half+1:end,:)),'fro')/norm(covariance,'fro');
conditionNumber=max(eigenvalues)/min(eigenvalues);
stable=all(isfinite(d(:))) && all(summary.BootstrapSE>0) && ...
    all(summary.SEHalfRatio>=.8 & summary.SEHalfRatio<=1.25) && ...
    all(eigenvalues>0) && conditionNumber<1e6 && halfCovarianceDifference<.25 && ...
    all(abs(summary.BootstrapSkewness)<1) && all(abs(summary.BootstrapExcessKurtosis)<2);
if stable
    L=chol(covariance,'lower'); objective='Bootstrap-covariance Gaussian quadratic';
    reason='Positive covariance, condition <1e6; split SE ratios [0.8,1.25]; split covariance relative Frobenius difference <0.25; |skew|<1 and |excess kurtosis|<2.';
else
    L=eye(8); objective='Ordinary SSE';
    reason='Bootstrap covariance or split-half precision failed prespecified numerical checks; same SSE for N0-N3.';
end
boot=struct('Summary',summary,'Deltas',d,'Covariance',covariance, ...
    'Seed',seed,'Replicates',nRep,'Generator','mt19937ar','Objective',objective, ...
    'WeightingReason',reason,'UseUncertaintyWeighting',stable,'Cholesky',L, ...
    'CovarianceConditionNumber',conditionNumber,'HalfCovarianceDifference',halfCovarianceDifference, ...
    'BaselineTrialProjections',{base},'OptoTrialProjections',{opto}, ...
    'BaselineSlices',{bs},'OptoSlices',{os},'BaselineTSTrials',{bt},'OptoTSTrials',{ot}, ...
    'Sampling','Independent saved conditions; shared baseline draws reused across targets.', ...
    'Recomputation','Fixed projection is linear; sampled means of validated per-trial projections equal projection of sampled mean maps.', ...
    'UncertaintyScope','Condition trial sampling only, conditional on frozen calibration/maps/masks; excludes drift and calibration uncertainty.');
end

function [values,slices,trials]=trialProjections(source,idx,W,mask,conditions,expected)
values=cell(numel(expected),1); slices=values; trials=values;
info=whos('-file',char(source),'DataTrial');
assert(~isempty(info) && info.size(1)==512 && info.size(2)==512 && ...
    info.size(3)==height(idx),'unifiedV1:neural:BootstrapSource','Native source/index dimensions disagree.');
% Historical sources may be pre-v7.3: one read-only load per run.
loaded=load(char(source),'DataTrial');
for c=conditions'
    rows=find(idx.IsValid & idx.ValidConditionIndex==c);
    [~,order]=sort(idx.ValidConditionPosition(rows)); rows=rows(order);
    slices{c}=idx.DataTrialSlice(rows); trials{c}=idx.TSTrial(rows);
    assert(~isempty(rows));
    maps=double(loaded.DataTrial(:,:,slices{c}));
    p=projectNeuralConditions(maps,W,mask);
    assert(all(isfinite(p.Normalized)), ...
        'unifiedV1:neural:BootstrapNonfinite','Nonfinite masked trial projection: no trial/pixel omission allowed.');
    values{c}=p.Normalized;
    averaged=projectNeuralConditions(mean(maps,3),W,mask);
    assert(abs(mean(values{c})-averaged.Normalized)<1e-12 && ...
        abs(averaged.Normalized-expected(c))<1e-12, ...
        'unifiedV1:neural:BootstrapProjection','Linear cache must reproduce validated condition map/projection.');
end
end

function q=percentile(sorted,p)
n=size(sorted,1); position=1+(n-1)*p; low=floor(position); high=ceil(position);
q=sorted(low,:)+(position-low)*(sorted(high,:)-sorted(low,:));
end
