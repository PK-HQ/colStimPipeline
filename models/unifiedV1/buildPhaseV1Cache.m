function cache = buildPhaseV1Cache(base,fComplex,decoder)
% Exact class pooling before likelihood evaluation (PowerN is fixed at one).
p = base.params; shape = size(base.complex{1}); n = numel(base.complex{1});
massC = fComplex/n; massS = (1-fComplex)/(4*n);
wC = zeros(shape); wS = zeros([shape 4]);
isPrimary = any(strcmp(decoder,{'Columnar','FeatureSF','FeatureSFPhase'}));
switch decoder
    case {'Columnar','FeatureSF','FeatureSFPhase'}
        common = base.spatialEnvelope.*repmat(reshape(-cosd(2*p.orientations),1,1,1,[]), ...
            p.nPixels,p.nPixels,numel(p.spatialFrequencies),1);
        sfMask = true(1,1,numel(p.spatialFrequencies));
        if ~strcmp(decoder,'Columnar'), sfMask = reshape(p.spatialFrequencies==2,1,1,[]); end
        wC = common.*sfMask;
        for phase = 1:4
            if ~strcmp(decoder,'FeatureSFPhase') || phase==1, wS(:,:,:,:,phase) = wC; end
        end
        % Exact full-tensor subset/value checks, before cache compression or fitting.
        assert(all(wC==0 | wC==common,'all'));
        assert(isequal(wC(:,:,sfMask(:),:),common(:,:,sfMask(:),:)));
        for phase = 1:4
            simpleWeight = wS(:,:,:,:,phase);
            if strcmp(decoder,'FeatureSFPhase') && phase~=1
                assert(nnz(simpleWeight)==0);
            else
                assert(isequal(simpleWeight,wC));
            end
        end
    case 'VisualMatchedFilter'
        visual = cell(1,2);
        for v = 1:2
            denominator = fComplex*base.poolC{v}+(1-fComplex)*base.poolS{v}+p.G50;
            visual{v} = base.complex{v}./denominator;
        end
        % Preserve the old visual-difference function as a named control.
        wC = buildFeatureDecoder(visual);
        for phase = 1:4
            r0 = base.simple{1}(:,:,:,:,phase)./(fComplex*base.poolC{1}+(1-fComplex)*base.poolS{1}+p.G50);
            r90 = base.simple{2}(:,:,:,:,phase)./(fComplex*base.poolC{2}+(1-fComplex)*base.poolS{2}+p.G50);
            wS(:,:,:,:,phase) = r90-r0;
        end
    otherwise
        error('phaseV1:Decoder','Unknown decoder.');
end
combinedWeight = massC*wC+massS*sum(wS,5);
support = wC~=0 | any(wS~=0,5); index = find(support);
cache = struct('decoder',decoder,'fComplex',fComplex,'massC',massC, ...
    'massPerSimplePhase',massS,'totalMass',n*(massC+4*massS), ...
    'G50',p.G50,'index',index,'shape',shape,'C',{{}},'S',{{}}, ...
    'QC',{{}},'QS',{{}},'O',{{}},'QO',{{}},'poolMeans',zeros(2,2), ...
    'optoPoolMeans',zeros(1,2),'canonicalVisualDV',NaN,'unitProjection',[], ...
    'primaryTensorNestingChecked',isPrimary);
referenceDV = zeros(1,2);
for v = 1:2
    nc = massC*wC.*base.complex{v};
    ns = massS*sum(wS.*base.simple{v},5);
    qc = fComplex*base.poolC{v}; qs = (1-fComplex)*base.poolS{v};
    cache.C{v} = nc(index); cache.S{v} = ns(index);
    cache.QC{v} = qc(index); cache.QS{v} = qs(index);
    referenceDV(v) = sum((nc(:)+ns(:))./(qc(:)+qs(:)+p.G50));
    cache.poolMeans(v,:) = [mean(qc(:)),mean(qs(:))];
end
canonicalDV = (-referenceDV(1)+referenceDV(2))/2;
assert(isfinite(canonicalDV) && canonicalDV>0,'Invalid canonical visual decoder response.');
cache.canonicalVisualDV = canonicalDV; % Diagnostic denominator only; never rescale weights.
cache.canonicalOrientationDV = referenceDV;
projection = zeros(1,2);
for t = 1:2
    weighted = combinedWeight.*base.drive{t};
    cache.O{t} = weighted(index); cache.QO{t} = base.drivePool{t}(index);
    projection(t) = sum(weighted(:));
    cache.optoPoolMeans(t) = mean(base.drivePool{t}(:));
end
cache.unitProjection = struct('T0',projection(1),'T90',projection(2), ...
    'T0RelativeToVisual',projection(1)/canonicalDV,'T90RelativeToVisual',projection(2)/canonicalDV, ...
    'canonicalVisualDV',canonicalDV, ...
    'poolT0',cache.optoPoolMeans(1),'poolT90',cache.optoPoolMeans(2), ...
    'definition','Raw mass-weighted projection of unit pre-normalization opto drive; relative diagnostic divides by mean correct-signed post-normalization canonical V0/V90 DV at 100 percent, visualGain=1, gOpto=0. No weight rescaling.');
cache.weightMaps = struct('complex',squeeze(mean(mean(wC,1),2)), ...
    'simple',squeeze(mean(mean(wS,1),2)));
% Recover the spatial factor from the implemented task-channel weight tensor.
cache.spatialWeight = [];
cache.orientationWeight = [];
if isPrimary
    center = (p.nPixels+1)/2;
    taskWeight = wC(:,:,p.spatialFrequencies==2,p.orientations==0);
    cache.spatialWeight = taskWeight/taskWeight(center,center);
    cache.orientationWeight = reshape(wC(center,center,p.spatialFrequencies==2,:),1,[]);
    assert(isequal(cache.orientationWeight,-cosd(2*p.orientations)));
    assert(isequal(cache.spatialWeight,base.spatialEnvelope));
end
cache.pairingTargets = [0 0;1 2;2 1];
cache.normalizationConvention = 'mass-weighted class mean before original SF/orientation/spatial pooling';
end
