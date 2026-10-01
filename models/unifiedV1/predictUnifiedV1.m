function [prediction,details] = predictUnifiedV1(cache,data,parameters,conditions)
% Evaluate each native grid directly; equal averaging over 0/90 trial classes.
if nargin<4, conditions = 1:3; end
prediction = nan([size(data.y),2]);
if nargout>1
    details = struct('noiseSigma',parameters.sigma, ...
        'decoderNames',{{'columnar','feature'}});
    details.DV = cell(1,3); details.correctSignedDV = cell(1,3);
    details.normalizationMean = cell(1,3);
end
for c = conditions
    x = data.xByCondition{c}; a = (reshape(x,1,[])/100).^2;
    probability = zeros(numel(x),2);
    if nargout>1
        dvByOrientation = zeros(numel(x),2,2);
        signedByOrientation = dvByOrientation; normByOrientation = zeros(numel(x),2);
    end
    for v = 1:2
        target = v;
        if c==3, target = 3-v; end
        gain = parameters.gOpto;
        if c==1, gain = 0; end
        % Bound temporary arrays independently of the native grid length.
        for first = 1:4:numel(x)
            bins = first:min(first+3,numel(x));
            numerator = cache.energy{v}*a(bins)+gain*cache.drive{target};
            pool = cache.pool{v}*a(bins)+parameters.etaNorm*gain*cache.drivePool{target};
            response = (numerator./(pool+cache.params.G50)).^cache.params.PowerN;
            dv = response.'*cache.weights;
            correctDV = (2*(v==2)-1)*dv;
            probability(bins,:) = probability(bins,:)+0.25*erfc(-correctDV/parameters.sigma/sqrt(2));
            if nargout>1
                dvByOrientation(bins,v,:) = reshape(dv,numel(bins),1,2);
                signedByOrientation(bins,v,:) = reshape(correctDV,numel(bins),1,2);
                normByOrientation(bins,v) = (cache.mass.'*pool/cache.totalMass).';
            end
        end
    end
    for d = 1:2
        prediction(c,data.valid(c,:),d) = 100*probability(:,d);
    end
    if nargout>1
        details.DV{c} = dvByOrientation;
        details.correctSignedDV{c} = signedByOrientation;
        details.normalizationMean{c} = normByOrientation;
    end
end
end
