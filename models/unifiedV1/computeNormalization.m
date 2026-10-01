function pool = computeNormalization(energy,p)
% Linear pooling over SF, preferred orientation, then retinotopic space.
assert(isequal(size(energy),[p.nPixels p.nPixels numel(p.spatialFrequencies) numel(p.orientations)]));
sf = p.spatialFrequencies; angles = p.orientations;
wsf = logGaussianSF(sf,sf(:),p.sfPoolSigmaOctaves);
wsf = wsf/sum(wsf(round(numel(sf)/2),:));
distance = abs(mod(angles-angles(:)+90,180)-90);
wo = p.orientationPoolDC + p.orientationPoolAmplitude* ...
    exp(-0.5*(distance/p.orientationPoolSigma).^2);
wo = wo./sum(wo,2);
mixed = zeros(size(energy));
for f = 1:numel(sf)
    for j = 1:numel(sf)
        mixed(:,:,f,:) = mixed(:,:,f,:)+energy(:,:,j,:)*wsf(f,j);
    end
end
mixed = reshape(reshape(mixed,[],numel(angles))*wo.',size(energy));
pool = zeros(size(energy));
sigma = sqrt(log(2)/2)/pi*(2^p.bandwidthOctaves+1)/ ...
    (2^p.bandwidthOctaves-1)./sf*p.aspectRatio;
for f = 1:numel(sf)
    radius = ceil(3*sigma(f)*p.pixelsPerDegree);
    t = (-radius:radius)/p.pixelsPerDegree;
    gaussian = exp(-0.5*(t/sigma(f)).^2); gaussian = gaussian/sum(gaussian);
    kernel = gaussian.'*gaussian;
    for o = 1:numel(angles)
        pool(:,:,f,o) = unifiedV1Filter(mixed(:,:,f,o),kernel);
    end
end
% FFT roundoff can produce tiny negative values from nonnegative input.
assert(min(pool(:)) >= -1e-12*max(1,max(abs(pool(:)))),'Negative normalization pool.');
pool = max(pool,0);
end
