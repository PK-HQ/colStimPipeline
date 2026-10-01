function testUnifiedV1Pooled()
% Tiny deterministic regression: gain placement, duplicate points and clipping.
cache = struct('energy',{{[1;2;3],[3;2;1]}}, ...
    'pool',{{[2;2;2],[2;2;2]}},'drive',{{[1;0;0],[0;0;1]}}, ...
    'drivePool',{{[.2;.3;.2],[.2;.3;.2]}},'weights',[[-1;0;1],[-2;.1;2]], ...
    'mass',ones(3,1),'totalMass',3,'params',struct('G50',.1,'PowerN',1));
x = [0 10 10 20];
data = struct('xByCondition',{{x,x,x}},'y',repmat([50 60 70 80],3,1), ...
    'valid',true(3,4),'total',repmat([40 20 20 20],3,1));
data.success = round(data.y/100.*data.total);
data.evaluation = struct('xByCondition',{{[0 10 20],[0 10 20],[0 10 20]}}, ...
    'y',nan(3,3),'valid',true(3,3));
data.nativeToUnique = {[1 2 2 3],[1 2 2 3],[1 2 2 3]};
parameters = struct('visualGain',1,'sigma',.7,'gOpto',.3,'etaNorm',.4);
direct = predictUnifiedV1(cache,data,parameters);
[cached,details] = predictUnifiedV1Pooled(cache,data,parameters);
assert(max(abs(direct(:)-cached(:)))<1e-12,'Native duplicate expansion changed predictions.');
assert(isequal(size(details.DV{1}),[4 2 2]),'Native DV expansion has wrong dimensions.');
parameters.visualGain = 2;
scaled = data;
for c = 1:3, scaled.xByCondition{c} = 2*x; end
direct = predictUnifiedV1(cache,scaled,parameters);
cached = predictUnifiedV1Pooled(cache,data,parameters);
assert(max(abs(direct(:)-cached(:)))<1e-12,'Gain did not scale effective contrast.');
repeat = predictUnifiedV1Pooled(cache,data,parameters);
assert(isequal(cached,repeat),'Pooled predictions are not deterministic.');
score = unifiedV1Likelihood(cached,data);
for d = 1:2
    probability = min(max(cached(:,:,d)/100,1e-10),1-1e-10);
    terms = -data.success.*log(probability)-(data.total-data.success).*log1p(-probability);
    assert(abs(score(d)-sum(terms(:)))<1e-10,'Nominal observation NLL mismatch.');
end
edge = zeros(3,4); edge(:,2:2:end) = 100;
assert(isfinite(unifiedV1Likelihood(edge,data)),'Probability clipping failed.');
fprintf('Pooled regression checks passed: native duplicates, contrast gain, deterministic NLL and clipping.\n');
end
