function out = simulateUnifiedV1(state,visual,opto,parameters)
% Full-resolution latent response for one stimulus, projected by BOTH decoders.
validateattributes(visual.contrast,{'numeric'},{'scalar','real','finite','>=',0,'<=',100});
v = find(state.visualOrientations==visual.orientation);
assert(isscalar(v),'Visual category must be 0 or 90 degrees.');
validateattributes(parameters.gOpto,{'numeric'},{'scalar','real','finite','nonnegative'});
validateattributes(parameters.etaNorm,{'numeric'},{'scalar','real','finite','nonnegative'});
validateattributes(parameters.sigma,{'numeric'},{'scalar','real','finite','positive'});
p = state.params;
[unitDrive,info] = makeOptoDrive(p,opto);
out.visualPopulation = state.energy{v}*(visual.contrast/100)^2;
out.optoDrive = parameters.gOpto*unitDrive;
out.normalizationSignal = state.pool{v}*(visual.contrast/100)^2 + ...
    parameters.etaNorm*parameters.gOpto*computeNormalization(unitDrive,p);
out.preNormalizationResponse = out.visualPopulation+out.optoDrive;
out.postNormalizationResponse = (out.preNormalizationResponse./ ...
    (out.normalizationSignal+p.G50)).^p.PowerN;
out.DV = zeros(1,2);
for d = 1:2
    w = state.decoders.weights{d};
    out.DV(d) = sum(w(:).*out.postNormalizationResponse(:));
end
out.correctSignedDV = (2*(v==2)-1)*out.DV;
out.noiseSigma = parameters.sigma;
out.pCorrect = 0.5*erfc(-out.correctSignedDV/parameters.sigma/sqrt(2));
out.decoderNames = state.decoders.names; out.optoInfo = info;
end
