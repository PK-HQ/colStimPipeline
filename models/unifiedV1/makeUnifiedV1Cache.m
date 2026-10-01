function cache = makeUnifiedV1Cache(state,opto,stride,fullCache)
% Full 101x101 encoder/pools; optional spatial quadrature only for optimization.
p = state.params; n = p.nPixels;
starts = 1:stride:n; ends = min(starts+stride-1,n);
nodes = floor((starts+ends)/2); lengths = ends-starts+1;
mass = lengths(:)*lengths(:).';
mass = repmat(mass,1,1,numel(p.spatialFrequencies),numel(p.orientations));
if nargin==4
    assert(fullCache.stride==1 && isequaln(fullCache.opto,opto) && isequaln(fullCache.params,p));
    index = reshape(1:numel(state.energy{1}),size(state.energy{1}));
    index = index(nodes,nodes,:,:); index = index(:);
    cache = fullCache; cache.stride = stride;
    cache.mass = mass(:); cache.totalMass = sum(cache.mass);
    cache.weights = fullCache.weights(index,:).*mass(:);
    for v = 1:2
        cache.energy{v} = fullCache.energy{v}(index);
        cache.pool{v} = fullCache.pool{v}(index);
        cache.drive{v} = fullCache.drive{v}(index);
        cache.drivePool{v} = fullCache.drivePool{v}(index);
    end
    return
end
cache.mass = mass(:); cache.totalMass = sum(cache.mass);
cache.params = p; cache.stride = stride; cache.opto = opto;
cache.weights = zeros(numel(mass),2);
cache.energy = cell(1,2); cache.pool = cell(1,2);
cache.drive = cell(1,2); cache.drivePool = cell(1,2);
for d = 1:2
    w = state.decoders.weights{d}(nodes,nodes,:,:);
    cache.weights(:,d) = w(:).*mass(:);
end
for v = 1:2
    e = state.energy{v}(nodes,nodes,:,:); q = state.pool{v}(nodes,nodes,:,:);
    cache.energy{v} = e(:); cache.pool{v} = q(:);
    specification = opto; specification.targetOrientation = state.visualOrientations(v);
    if isfield(opto,'masksByOrientation')
        assert(iscell(opto.masksByOrientation) && numel(opto.masksByOrientation)==2);
        specification.mask = opto.masksByOrientation{v};
    end
    drive = makeOptoDrive(p,specification);
    pool = computeNormalization(drive,p);
    drive = drive(nodes,nodes,:,:); pool = pool(nodes,nodes,:,:);
    cache.drive{v} = drive(:); cache.drivePool{v} = pool(:);
end
end
