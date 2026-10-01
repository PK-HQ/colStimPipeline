function report = testUnifiedV1(state,opto,cache)
% Focused deterministic scientific invariants, without files or animal data.
p = state.params;
w = logGaussianSF(2.^(-3:3),1,1);
assert(w(4)==1 && isequal(w,fliplr(w)) && all(diff(w(4:end))<0));
x = reshape(1:25,5,5); k = [1 2 1;2 4 2;1 2 1]/16;
assert(max(abs(unifiedV1Filter(x,k)-conv2(x,k,'same')),[],'all')<1e-12);
parameters = struct('gOpto',0,'etaNorm',1,'sigma',0.5);
visual = struct('orientation',90,'contrast',12.5);
a = simulateUnifiedV1(state,visual,opto,parameters);
expected = (state.energy{2}*(0.125^2)./(state.pool{2}*(0.125^2)+p.G50)).^p.PowerN;
assert(max(abs(a.postNormalizationResponse(:)-expected(:)))<1e-12);
parameters.gOpto = 2; parameters.etaNorm = 0;
b = simulateUnifiedV1(state,visual,opto,parameters);
expected = b.optoDrive./(state.pool{2}*(0.125^2)+p.G50);
assert(max(abs(b.postNormalizationResponse(:)-a.postNormalizationResponse(:)-expected(:)))<1e-10);
for d = 1:2
    weights = state.decoders.weights{d};
    assert(abs(b.DV(d)-sum(weights(:).*b.postNormalizationResponse(:)))<1e-12);
end
assert(~state.decoders.training.optoUsed && ~state.decoders.training.behaviorUsed);
column = state.decoders.weights{1};
for o = 1:numel(p.orientations)
    values = column(:,:,:,o);
    assert(max(values(:))==min(values(:)));
end
% Reuse the established native-grid/count constructor for synthetic data.
m = struct('xBaseline',[0 12.5 NaN],'xConOpto',[0 5 12.5], ...
    'xInconOpto',[0 NaN NaN],'yBaseline',[50 60 NaN], ...
    'yConOpto',[70 75 80],'yInconOpto',[30 NaN NaN],'fittedParams',zeros(1,12));
[data,ok] = billSavedData(m,1); assert(ok);
oldRng = rng; cleanup = onCleanup(@() rng(oldRng)); %#ok<NASGU>
rng(1); pred1 = predictUnifiedV1(cache,data,parameters);
rng(77); pred2 = predictUnifiedV1(cache,data,parameters);
assert(isequaln(pred1,pred2) && all(isfinite(unifiedV1Likelihood(pred1,data))));
% Verify direct population simulation and cached native-grid evaluation agree.
zero = struct('gOpto',0,'etaNorm',1,'sigma',0.5);
pred0 = predictUnifiedV1(cache,data,zero);
direct = simulateUnifiedV1(state,visual,opto,zero);
for d = 1:2
    assert(abs(pred0(1,2,d)/100-direct.pCorrect(d))<1e-8);
    assert(abs(pred0(1,1,d)-50)<1e-12);
end
s1 = opto; s1.numColumns = 1; s1.scaling = 'fixedPerColumn';
s2 = s1; s2.numColumns = 32;
d1 = makeOptoDrive(p,s1); d2 = makeOptoDrive(p,s2);
assert(abs(sum(d2(:))/sum(d1(:))-32)<1e-10);
s1.scaling = 'fixedTotal'; s2.scaling = 'fixedTotal';
d1 = makeOptoDrive(p,s1); d2 = makeOptoDrive(p,s2);
assert(abs(sum(d2(:))/sum(d1(:))-1)<1e-10);
assert(~isequal(d1,d2) && isequal(state.params,p));
bad = pred1; bad(1,1,1) = NaN; loss = unifiedV1Likelihood(bad,data);
assert(isinf(loss(1)));
report = struct('passed',true,'checks',{{'log-Gaussian octave tuning', ...
    'explicit filter boundary/crop','zero-opto baseline','etaNorm zero additive input', ...
    'shared encoded population','visual-only feature weights','true columnar SF pooling', ...
    'native unequal grids/counts','determinism independent of RNG','cache versus full projection', ...
    'fixed-total/per-column scaling','invalid-prediction penalty'}});
fprintf('Unified V1: %d focused sanity checks passed.\n',numel(report.checks));
end
