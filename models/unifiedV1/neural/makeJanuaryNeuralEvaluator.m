function [evaluate,details]=makeJanuaryNeuralEvaluator(calibrated,linkage)
%MAKEJANUARYNEURALEVALUATOR Reuse the exact validated upstream observer.
% Returned handle takes PHYSICAL [gOpto1 etaNorm]; decoder fields untouched.
assert(calibrated.Calibration.PositiveSlope && calibrated.Calibration.Slope>0);
assert(calibrated.CheckpointContext.ClusterID==1);
donor=calibrated.FrozenParameterSource; points=calibrated.Comparison;
assert(height(points)==8 && isequal(points.R4Condition,linkage.EmpiricalMatchedDifferences.R4Condition));
base=buildPhaseV1Encoder(); frozen=donor.Parameters;
baseline=zeros(8,1); target=linkage.Patterns.TargetOrientation(points.R4Condition);
for k=1:8
    assert(points.VisualOrientation(k)==linkage.BaselineConditions.GaborOrt(points.R2Condition(k)));
    assert(points.Contrast(k)==linkage.BaselineConditions.StimCon(points.R2Condition(k)));
    baseline(k)=observePhaseV1Population(base,donor.FComplex,points.VisualOrientation(k), ...
        points.Contrast(k),frozen,[]);
end
assert(max(abs(baseline-points.RawModelBaseline))<1e-12);
% Cache duplicate zero-input conditions without merging empirical identities.
inputs=[points.VisualOrientation points.Contrast target];
inputs(points.Contrast==0,1)=0;
[uniqueInputs,~,indices]=unique(inputs,'rows');
memo=containers.Map('KeyType','char','ValueType','any');
evaluate=@predict;
details=struct('FrozenDonor',donor,'PointIdentities',points(:, ...
    {'R4Condition','R2Condition','Target','VisualOrientation','Contrast'}), ...
    'BaselineRaw',baseline,'Slope',calibrated.Calibration.Slope, ...
    'InterceptFrozen',calibrated.Calibration.Intercept, ...
    'ForwardPath','buildPhaseV1Encoder -> observePhaseV1Population; no decoder evaluation');
    function delta=predict(theta)
        validateattributes(theta,{'numeric'},{'real','finite','vector','numel',2,'nonnegative'});
        % g=0 is exactly the already evaluated no-opto baseline for every eta.
        if theta(1)==0, delta=zeros(8,1); return; end
        key=sprintf('%.17g,%.17g',theta(1),theta(2));
        if isKey(memo,key), delta=memo(key); return; end
        par=frozen; par.gOpto=theta(1); par.etaNorm=theta(2);
        raw=zeros(size(uniqueInputs,1),1);
        for j=1:numel(raw)
            raw(j)=observePhaseV1Population(base,donor.FComplex,uniqueInputs(j,1), ...
                uniqueInputs(j,2),par,uniqueInputs(j,3));
        end
        delta=calibrated.Calibration.Slope*(raw(indices)-baseline);
        assert(all(isfinite(delta)));
        memo(key)=delta;
    end
end
