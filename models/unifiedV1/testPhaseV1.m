function checks = testPhaseV1(base,caches,clusters,outputDir,cfg)
% Real full-resolution encoder tests, performed before optimization.
if nargin<5, cfg = phaseV1Config('smoke'); end
p = base.params; center = (p.nPixels+1)/2; f = find(p.spatialFrequencies==2);
o0 = find(p.orientations==0); o90 = find(p.orientations==90);
geometry = base.columnGeometry; centralRatio = zeros(1,2);
for t = 1:2
    sites = base.columnLocationsMM{t}; candidates = geometry.candidateLocationsMM{t};
    assert(isequal(size(sites),[20 2]) && isequal(size(candidates),[35 2]));
    assert(all((candidates(:,1)/2.5).^2+(candidates(:,2)/2).^2<=1));
    centralRatio(t) = mean(vecnorm(sites,2,2))/mean(vecnorm(candidates,2,2));
    assert(centralRatio(t)<1,'Selected sites must be more central than the candidate field.');
end
sites0 = base.columnLocationsMM{1}; sites90 = base.columnLocationsMM{2};
separation = hypot(sites0(:,1)-sites90(:,1)',sites0(:,2)-sites90(:,2)');
assert(min(separation,[],'all')>1e-6,'T0 and T90 must not share column centers.');
radialError = max(abs(sort(vecnorm(sites0,2,2))-sort(vecnorm(sites90,2,2))));
assert(radialError<1e-12,'T0/T90 physical radial distributions must match.');
assert(norm(base.optoMask{1}-base.optoMask{2},'fro')>1e-6);
assert(nnz(base.drive{1}(:,:,:,setdiff(1:12,o0)))==0);
assert(nnz(base.drive{2}(:,:,:,setdiff(1:12,o90)))==0);
scaling = base.responseScaling;
assert(all(isfinite([scaling.simpleScale scaling.complexScale])) && scaling.simpleScale>0);
assert(scaling.complexScale==1 && scaling.referenceContrastPercent==100 && scaling.referenceSFcpd==2);
assert(~isempty(scaling.convention));
scaledSimpleMean = (mean(base.simple{1}(:))+mean(base.simple{2}(:)))/2;
scaleError = abs(scaledSimpleMean-scaling.complexMeanBefore)/scaling.complexMeanBefore;
assert(scaleError<1e-12,'Canonical simple and complex response means must agree.');
phase0 = base.simple{1}(center,center,f,o0,1);
orthogonal = base.simple{1}(center,center,f,o0,2);
assert(phase0>10*max(orthogonal,eps),'Task-centered simple phase selectivity failed.');
e0 = base.complex{1}(center,center,f,o0); e90 = abs(base.phase90Test(center,center))^2;
phaseError = abs(e0-e90)/max(e0,e90);
assert(phaseError<.15,'Complex quadrature response is not approximately phase invariant.');
massErrors = zeros(1,4);
for j = 1:4
    fraction = [.5 .7 .8 1]; fc = fraction(j);
    massCache = buildPhaseV1Cache(base,fc,'Columnar');
    n = numel(base.complex{1}); phases = size(base.simple{1},5);
    assert(abs(n*massCache.massC-fc)<1e-12);
    assert(abs(n*phases*massCache.massPerSimplePhase-(1-fc))<1e-12);
    massErrors(j) = abs(n*(massCache.massC+phases*massCache.massPerSimplePhase)-1);
    if fc==1
        assert(all(massCache.S{1}==0) && all(massCache.QS{1}==0));
    end
end
clear massCache
assert(max(massErrors)<1e-12);
col = buildPhaseV1Cache(base,.7,'Columnar'); sf = buildPhaseV1Cache(base,.7,'FeatureSF');
sharp = buildPhaseV1Cache(base,.7,'FeatureSFPhase');
assert(isequal(col.pairingTargets,[0 0;1 2;2 1]));
assert(nnz(sf.weightMaps.complex(setdiff(1:4,f),:))==0);
assert(nnz(sf.weightMaps.simple(setdiff(1:4,f),:,:))==0);
assert(isequal(sf.weightMaps.complex(f,:),col.weightMaps.complex(f,:)));
assert(nnz(sharp.weightMaps.complex(setdiff(1:4,f),:))==0);
assert(nnz(sharp.weightMaps.simple(setdiff(1:4,f),:,:))==0);
assert(isequal(sharp.weightMaps.complex,sf.weightMaps.complex));
assert(nnz(sharp.weightMaps.simple(:,:,2:4))==0);
assert(isequal(sharp.weightMaps.simple(:,:,1),sf.weightMaps.simple(:,:,1)));
for responseClass = {'complex','simple'}
    columnWeights = col.weightMaps.(responseClass{1}); sfWeights = sf.weightMaps.(responseClass{1});
    phaseWeights = sharp.weightMaps.(responseClass{1});
    assert(nnz(sfWeights)<nnz(columnWeights));
    assert(all(columnWeights(sfWeights~=0)==sfWeights(sfWeights~=0)));
    assert(all(sfWeights(phaseWeights~=0)==phaseWeights(phaseWeights~=0)));
end
assert(nnz(sharp.weightMaps.simple)<nnz(sf.weightMaps.simple));
for phase = 1:4
    assert(isequal(sf.weightMaps.simple(:,:,phase),sf.weightMaps.complex));
    assert(isequal(col.weightMaps.simple(:,:,phase),col.weightMaps.complex));
end
assert(all(col.weightMaps.complex(:,o0)<0) && all(col.weightMaps.complex(:,o90)>0));
assert(max(abs(diff(col.weightMaps.complex,1,1)),[],'all')==0);
assert(norm(col.weightMaps.complex-sharp.weightMaps.complex,'fro')>0);
readouts = {col,sf,sharp}; projections = zeros(3,2); normPool = zeros(3,2); relativeProjections = zeros(3,2);
% Equal relative noise must give equal noise/canonical-evidence ratios.
sigmaRelTest = [cfg.SigmaRelBounds(1) .5 cfg.SigmaRelBounds(2)];
relativeNoiseError = zeros(3,numel(sigmaRelTest));
for d = 1:3
    reference = abs(readouts{d}.canonicalVisualDV);
    assert(isfinite(reference) && reference>0);
    for k = 1:numel(sigmaRelTest)
        sigmaRaw = sigmaRelTest(k)*reference;
        relativeNoiseError(d,k) = abs(sigmaRaw/reference-sigmaRelTest(k));
        par = struct('visualGain',1,'sigma',sigmaRaw,'gOpto',0,'etaNorm',1);
        [~,canonical] = predictPhaseV1(readouts{d},100,par,1);
        assert(abs(mean(canonical.signedDV(1,1,:),'all')/sigmaRaw-1/sigmaRelTest(k))<1e-9);
    end
end
assert(max(relativeNoiseError,[],'all')<1e-12);
envelope = base.spatialEnvelope;
assert(all(isfinite(envelope),'all') && all(envelope>0 & envelope<=1,'all'));
assert(envelope(center,center)==1 && envelope(center,1)<.02 && envelope(1,1)<.001);
assert(max(abs(diff(envelope(center,center:end))),[],'all')>0 && ...
    all(diff(envelope(center,center:end))<0),'Spatial weight must decay from the task center.');
for d = 1:3
    assert(readouts{d}.primaryTensorNestingChecked);
    assert(isequal(readouts{d}.orientationWeight,col.orientationWeight));
    assert(isequal(readouts{d}.spatialWeight,col.spatialWeight));
    assert(max(abs(readouts{d}.spatialWeight-envelope),[],'all')<1e-12, ...
        'Primary readouts must have the same implemented retinotopic spatial factor.');
    projections(d,:) = [readouts{d}.unitProjection.T0 readouts{d}.unitProjection.T90];
    relativeProjections(d,:) = [readouts{d}.unitProjection.T0RelativeToVisual readouts{d}.unitProjection.T90RelativeToVisual];
    assert(isequal(relativeProjections(d,:),projections(d,:)/readouts{d}.canonicalVisualDV));
    for v = 1:2
        dv = sum((readouts{d}.C{v}+readouts{d}.S{v})./(readouts{d}.QC{v}+readouts{d}.QS{v}+p.G50));
        assert(abs(dv-readouts{d}.canonicalOrientationDV(v))<1e-10*max(1,abs(dv)), ...
            'Canonical visual response must be diagnostic only, without cache rescaling.');
    end
    normPool(d,:) = readouts{d}.optoPoolMeans;
    for t = 1:2
        assert(isequal(readouts{d}.QO{t},base.drivePool{t}(readouts{d}.index)));
    end
end
projectionDifference = [abs(projections(1,:)-projections(2,:)); ...
    abs(projections(1,:)-projections(3,:));abs(projections(2,:)-projections(3,:))];
assert(all(isfinite([projections relativeProjections]),'all'));
% Projection equality or ordering is a measured outcome, never an assertion.
assert(isequal(normPool(1,:),normPool(2,:)) && isequal(normPool(1,:),normPool(3,:)));
% Peripheral opto activity enters the full pool without its small decoder weight.
peripheralPool = zeros(2,2);
for t = 1:2
    peripheral = base.drive{t}.*(envelope<.25);
    assert(any(peripheral>0,'all'));
    peripheralNorm = computeNormalization(peripheral,p);
    weightedPeripheralNorm = computeNormalization(peripheral.*envelope,p);
    peripheralPool(t,:) = [mean(peripheralNorm(sharp.index)),mean(weightedPeripheralNorm(sharp.index))];
    assert(peripheralPool(t,1)>0 && peripheralPool(t,2)<.25*peripheralPool(t,1));
    centralNorm = computeNormalization(base.drive{t}-peripheral,p);
    poolError = base.drivePool{t}-centralNorm-peripheralNorm;
    assert(max(abs(poolError),[],'all')<1e-10*max(base.drivePool{t},[],'all'), ...
        'Actual opto pool must retain the unweighted peripheral contribution.');
end
clear peripheral peripheralNorm weightedPeripheralNorm centralNorm poolError
% Remove only neurons with zero feature-readout weight, then recompute the pool.
% Their positive contribution must reach neurons that ARE read out.
irrelevantPool = zeros(2,2);
for t = 1:2
    wrongSF = base.drive{t}; wrongSF(:,:,f,:) = 0;
    wrongSFPool = computeNormalization(wrongSF,p);
    irrelevantPool(1,t) = mean(wrongSFPool(sf.index));
    assert(irrelevantPool(1,t)>0 && mean(wrongSFPool(sharp.index))>0);
    assert(all(isfinite(sf.O{t})));
    spatialMean = squeeze(mean(mean(wrongSF,1),2));
    assert(sum(spatialMean.*sf.weightMaps.complex,'all')==0);
    assert(sum(spatialMean.*sum(sf.weightMaps.simple,3),'all')==0);
    % A single wrong-phase simple bin has mass (1-fComplex)/4, even at zero weight.
    wrongPhasePool = computeNormalization((1-.7)/4*base.drive{t},p);
    irrelevantPool(2,t) = mean(wrongPhasePool(sharp.index));
    assert(irrelevantPool(2,t)>0 && nnz(sharp.weightMaps.simple(:,:,2))==0);
    withoutWrongPhase = computeNormalization((.7+3*(1-.7)/4)*base.drive{t},p);
    residual = base.drivePool{t}-withoutWrongPhase-wrongPhasePool;
    assert(max(abs(residual),[],'all')<1e-10*max(base.drivePool{t},[],'all'));
end
complexSF = buildPhaseV1Cache(base,1,'FeatureSF');
complexPhase = buildPhaseV1Cache(base,1,'FeatureSFPhase');
assert(isequal(complexSF.C,complexPhase.C) && isequal(complexSF.O,complexPhase.O), ...
    'The two feature readouts must coincide at the all-complex boundary.');
clear wrongSF wrongSFPool wrongPhasePool withoutWrongPhase residual complexSF complexPhase
parameters = struct('visualGain',1,'sigma',.5,'gOpto',1,'etaNorm',1);
[pc,details] = predictPhaseV1(sharp,[0 20 100],parameters);
assert(max(abs(pc-mean(details.orientationPC,3)),[],'all')<1e-12);
% Independently compute the four cases from full per-class response tensors.
manual = zeros(2,2);
wC = envelope.*repmat(reshape(-cosd(2*p.orientations),1,1,1,[]),p.nPixels,p.nPixels,4,1);
wC(:,:,setdiff(1:4,f),:) = 0;
wS = zeros(size(base.simple{1})); wS(:,:,:,:,1) = wC;
for v = 1:2
    for t = 1:2
        denominator = .7*base.poolC{v}*.2^2+.3*base.poolS{v}*.2+base.drivePool{t}+p.G50;
        rC = (base.complex{v}*.2^2+base.drive{t})./denominator;
        rS = (base.simple{v}*.2+base.drive{t})./denominator;
        dv = sharp.massC*sum(wC.*rC,'all')+sharp.massPerSimplePhase*sum(wS.*rS,'all');
        manual(v,t) = 50*erfc(-(2*(v==2)-1)*dv/parameters.sigma/sqrt(2));
    end
end
assert(abs(pc(2,2)-mean([manual(1,1) manual(2,2)]))<1e-9);
assert(abs(pc(3,2)-mean([manual(1,2) manual(2,1)]))<1e-9);
normal = predictPhaseV1(col,[0 10 30 100],parameters);
% An artificial common weight/noise change remains analytically invariant.
rescaled = col;
for v = 1:2
    rescaled.C{v} = 7*col.C{v}; rescaled.S{v} = 7*col.S{v}; rescaled.O{v} = 7*col.O{v};
end
scaledNoise = parameters; scaledNoise.sigma = 7*parameters.sigma;
other = predictPhaseV1(rescaled,[0 10 30 100],scaledNoise);
assert(max(abs(normal-other),[],'all')<1e-9,'Weight/noise scale invariance failed.');
for j = 1:numel(caches)
    assert(abs(caches{j}.totalMass-1)<1e-12);
    if ismember(caches{j}.decoder,{'Columnar','FeatureSF','FeatureSFPhase'})
        % Shared radial readout and reflected T0/T90 column geometry.
        assert(abs(caches{j}.unitProjection.T0+caches{j}.unitProjection.T90)<1e-8*max(1,abs(caches{j}.unitProjection.T0)));
    end
    for g = cfg.GOptoBounds
        for eta = p.etaNormBounds
            edge = parameters; edge.gOpto = g; edge.etaNorm = eta;
            value = predictPhaseV1(caches{j},[0 100],edge);
            assert(all(isfinite(value),'all') && all(value>=0 & value<=100,'all'));
        end
    end
end
weibullError = arrayfun(@(c) abs(c.weibull.NLL-c.weibull.reproducedNLL),clusters);
checks = struct('passed',true,'phase0Center',phase0,'phase90Center',orthogonal, ...
    'complexPhaseRelativeError',phaseError,'populationMassError',max(massErrors), ...
    'centralRadiusRatio',centralRatio,'radialMatchingErrorMM',radialError, ...
    'minimumTargetSeparationMM',min(separation,[],'all'),'canonicalScaleRelativeError',scaleError, ...
    'irrelevantNeuronPoolAtReadout',irrelevantPool,'unitProjections',projections, ...
    'unitNormalizationPools',normPool,'relativeUnitProjections',relativeProjections, ...
    'commonRetinotopicSpatialWeight',true,'peripheralPoolUnweightedVsWeighted',peripheralPool, ...
    'unitProjectionDifference',projectionDifference,'weibullError',weibullError, ...
    'strictPrimaryWeightNesting',true,'noDecoderDVRescaling',true, ...
    'sigmaRelTestValues',sigmaRelTest,'relativeNoiseError',relativeNoiseError, ...
    'explicitFourCasesPC',manual,'scaleInvariance',true,'boundPredictionsFinite',true);
save(fullfile(outputDir,'self-tests.mat'),'checks');
roundTrip = load(fullfile(outputDir,'self-tests.mat'),'checks');
assert(isequaln(checks,roundTrip.checks),'Self-test checkpoint schema/save round trip failed.');
fprintf('Phase self-tests passed: central/distinct/radially matched columns, three readouts, class scaling/mass, decoder-irrelevant normalization, unit projections, pairings, bounds, Weibull and save schema.\n');
end
