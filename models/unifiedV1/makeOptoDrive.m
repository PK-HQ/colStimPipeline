function [drive,info] = makeOptoDrive(p,opto)
% Broad, equal SF recruitment in one preferred-orientation channel.
% power is a nonnegative effective input; physical calibration is not inferred.
required = {'targetOrientation','numColumns','power','scaling','mask'};
assert(all(isfield(opto,required)),'Explicit opto specification is required.');
validateattributes(opto.numColumns,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(opto.power,{'numeric'},{'scalar','real','finite','nonnegative'});
target = find(p.orientations==mod(opto.targetOrientation,180));
assert(isscalar(target),'Target must match a preferred-orientation channel.');
axisPixels = (1:p.nPixels)-(p.nPixels+1)/2;
[x,y] = meshgrid(axisPixels);
unitMask = exp(-(x.^2+y.^2)/(2*p.singleColumnSigmaPixels^2));
unitMass = sum(unitMask(:));
if isempty(opto.mask)
    sigma = p.singleColumnSigmaPixels*sqrt(opto.numColumns);
    mask = exp(-(x.^2+y.^2)/(2*sigma^2));
    mask = mask/sum(mask(:))*unitMass*opto.numColumns;
    geometry = 'centered Gaussian equivalent columns';
else
    mask = opto.mask;
    assert(isequal(size(mask),[p.nPixels p.nPixels]),'Mask must match the encoder grid.');
    validateattributes(mask,{'numeric'},{'real','finite','nonnegative'});
    assert(any(mask(:)>0),'Empty stimulation mask.');
    geometry = 'supplied mask; numColumns is metadata, not reconstructed';
end
switch opto.scaling
    case 'fixedPerColumn'
        % Supplied masks retain their spatial amplitudes.
    case 'fixedTotal'
        mask = mask/sum(mask(:))*unitMass;
    otherwise
        error('UnifiedV1:Scaling','Choose fixedPerColumn or fixedTotal.');
end
drive = zeros(p.nPixels,p.nPixels,numel(p.spatialFrequencies),numel(p.orientations));
drive(:,:,:,target) = repmat(p.G50*opto.power*mask,1,1,numel(p.spatialFrequencies));
info = struct('geometry',geometry,'spatialMask',mask,'numColumns',opto.numColumns, ...
    'power',opto.power,'scaling',opto.scaling,'spatialMass',sum(mask(:)), ...
    'effectivePerColumnBudget',opto.power*sum(mask(:))/unitMass/opto.numColumns, ...
    'effectiveTotalBudget',opto.power*sum(mask(:))/unitMass);
end
