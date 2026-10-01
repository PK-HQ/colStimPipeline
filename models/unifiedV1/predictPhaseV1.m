function [pc,details] = predictPhaseV1(cache,x,parameters,conditions)
% Compute V0+T0, V0+T90, V90+T90 and V90+T0 explicitly, then merge PC.
if nargin<4, conditions = 1:3; end
x = x(:)'; a = parameters.visualGain*x/100;
pc = nan(3,numel(x));
if nargout>1
    details = struct('DV',nan(3,numel(x),2),'signedDV',nan(3,numel(x),2), ...
        'orientationPC',nan(3,numel(x),2),'normalizationMean',nan(3,numel(x),2), ...
        'pairingTargets',cache.pairingTargets);
end
for condition = conditions
    merged = zeros(1,numel(x));
    for v = 1:2
        t = cache.pairingTargets(condition,v); g = parameters.gOpto;
        if t==0, g = 0; t = 1; end
        for first = 1:4:numel(x)
            use = first:min(first+3,numel(x)); amplitude = a(use);
            denominator = cache.QC{v}*(amplitude.^2)+cache.QS{v}*amplitude+ ...
                parameters.etaNorm*g*cache.QO{t}+cache.G50;
            numerator = cache.C{v}*(amplitude.^2)+cache.S{v}*amplitude+g*cache.O{t};
            dv = sum(numerator./denominator,1);
            signed = (2*(v==2)-1)*dv;
            probability = .5*erfc(-signed/parameters.sigma/sqrt(2));
            merged(use) = merged(use)+.5*probability;
            if nargout>1
                details.DV(condition,use,v) = dv;
                details.signedDV(condition,use,v) = signed;
                details.orientationPC(condition,use,v) = 100*probability;
                details.normalizationMean(condition,use,v) = ...
                    cache.poolMeans(v,1)*amplitude.^2+cache.poolMeans(v,2)*amplitude+ ...
                    parameters.etaNorm*g*cache.optoPoolMeans(t);
            end
        end
    end
    pc(condition,:) = 100*merged;
end
end
