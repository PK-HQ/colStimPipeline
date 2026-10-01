function rf = makeV1RFs(p)
% Gaussian-envelope normalized, DC-removed complex quadrature Gabor RFs.
sf = p.spatialFrequencies;
sigmaOrth = sqrt(log(2)/2)/pi * ...
    (2^p.bandwidthOctaves+1)/(2^p.bandwidthOctaves-1)./sf;
sigmaParallel = sigmaOrth*p.aspectRatio;
mass = logGaussianSF(sf,p.sfPeak,p.sfDistributionSigmaOctaves);
mass = mass/sum(mass);
rf = cell(numel(sf),numel(p.orientations));
for f = 1:numel(sf)
    radius = ceil(3*sigmaParallel(f)*p.pixelsPerDegree);
    [x,y] = meshgrid((-radius:radius)/p.pixelsPerDegree);
    for o = 1:numel(p.orientations)
        theta = -p.orientations(o);
        u = x*cosd(theta)+y*sind(theta);
        v = -x*sind(theta)+y*cosd(theta);
        envelope = exp(-0.5*((u/sigmaOrth(f)).^2+(v/sigmaParallel(f)).^2));
        kernel = envelope.*exp(1i*2*pi*sf(f)*u)/sum(envelope(:))*mass(f);
        rf{f,o} = kernel-mean(kernel(:));
    end
end
end
