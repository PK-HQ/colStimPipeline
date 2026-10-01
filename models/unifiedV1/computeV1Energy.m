function [energy,quadrature] = computeV1Energy(p,rf,orientation,contrast)
% Preserve access to complex pre-energy responses when a second output is used.
validateattributes(contrast,{'numeric'},{'scalar','real','finite','>=',0,'<=',100});
validateattributes(orientation,{'numeric'},{'scalar','real','finite'});
axisDegrees = ((1:p.nPixels)-(p.nPixels+1)/2)/p.pixelsPerDegree;
[x,y] = meshgrid(axisDegrees);
u = x*cosd(orientation)+y*sind(orientation);
stimulus = exp(-(x.^2+y.^2)/(2*p.stimulusSigmaDegrees^2)).* ...
    cos(2*pi*p.stimulusSF*u)*contrast/200;
energy = zeros(p.nPixels,p.nPixels,numel(p.spatialFrequencies),numel(p.orientations));
if nargout>1, quadrature = complex(energy); end
for f = 1:size(rf,1)
    for o = 1:size(rf,2)
        q = unifiedV1Filter(stimulus,rf{f,o});
        energy(:,:,f,o) = abs(q).^2;
        if nargout>1, quadrature(:,:,f,o) = q; end
    end
end
end
