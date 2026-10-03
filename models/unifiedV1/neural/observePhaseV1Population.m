function [observable,state] = observePhaseV1Population(base,fComplex,visualOrientation,contrast,parameters,targetOrientation)
%OBSERVEPHASEV1POPULATION Exact upstream Phase V1 state before decoder weights.
% Reuse buildPhaseV1Encoder outputs. No second encoder, tuning or resampling.
% targetOrientation=[] explicitly means no patterned drive (counterfactual
% if empirical target unresolved); 0/90 uses existing canonical drive template.
validateattributes(fComplex,{'numeric'},{'scalar','real','finite','>=',0,'<=',1});
validateattributes(contrast,{'numeric'},{'scalar','real','finite','>=',0,'<=',100});
assert(ismember(visualOrientation,[0 90]),'unifiedV1:neural:UnsupportedVisual','Canonical Phase V1 supports V0/V90.');
assert(base.params.PowerN==1,'unifiedV1:neural:PopulationExponent','Exact class aggregation requires PowerN=1.');
validateattributes(parameters.visualGain,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(parameters.gOpto,{'numeric'},{'scalar','real','finite','nonnegative'});
validateattributes(parameters.etaNorm,{'numeric'},{'scalar','real','finite','nonnegative'});
v=1+(visualOrientation==90); a=parameters.visualGain*contrast/100;
complexNumerator=base.complex{v}*a^2;
simpleNumerator=mean(base.simple{v},5)*a;
visualPool=fComplex*base.poolC{v}*a^2+(1-fComplex)*base.poolS{v}*a;
opto=zeros(size(complexNumerator)); optoPool=opto;
if ~isempty(targetOrientation)
    assert(isscalar(targetOrientation) && ismember(targetOrientation,[0 90]), ...
        'unifiedV1:neural:UnsupportedTarget','Target must be explicitly 0 or 90.');
    t=1+(targetOrientation==90);
    opto=parameters.gOpto*base.drive{t};
    optoPool=parameters.etaNorm*parameters.gOpto*base.drivePool{t};
end
denominator=visualPool+optoPool+base.params.G50;
% Same denominator for every class/phase: exact arithmetic class marginal.
population=(fComplex*complexNumerator+(1-fComplex)*simpleNumerator+opto)./denominator;
zero=find(base.params.orientations==0); ninety=find(base.params.orientations==90);
assert(isscalar(zero) && isscalar(ninety),'unifiedV1:neural:ModelOrientationLabels','Model must have unique 0/90 channels.');
difference=population(:,:,:,ninety)-population(:,:,:,zero);
observable=mean(difference(:));
if nargout>1
    state=struct('Population',population,'Denominator',denominator, ...
        'Preferred0Mean',mean(reshape(population(:,:,:,zero),[],1)), ...
        'Preferred90Mean',mean(reshape(population(:,:,:,ninety),[],1)), ...
        'ObservableDefinition','Uniform spatial/SF mean of preferred90 minus preferred0; exact fraction/phase marginal before any behavioral decoder', ...
        'TargetOrientation',targetOrientation,'VisualOrientation',visualOrientation, ...
        'Contrast',contrast,'Parameters',parameters,'FComplex',fComplex);
end
end
