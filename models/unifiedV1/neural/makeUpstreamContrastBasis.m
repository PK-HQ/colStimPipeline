function basis=makeUpstreamContrastBasis(base,fComplex,parameters)
%MAKEUPSTREAMCONTRASTBASIS Reuse frozen encoder coefficients, no new encoder.
% X: C40 visual numerator, V: C40 visual denominator pool.
% D: unit-g target numerator, Q: unit-(eta*g) target denominator pool.
assert(base.params.PowerN==1);
validateattributes(fComplex,{'numeric'},{'scalar','>=',0,'<=',1});
validateattributes(parameters.visualGain,{'numeric'},{'scalar','finite','positive'});
a=parameters.visualGain*.4;
X=cell(1,2); V=X;
for v=1:2
    X{v}=fComplex*base.complex{v}*a^2+(1-fComplex)*mean(base.simple{v},5)*a;
    V{v}=fComplex*base.poolC{v}*a^2+(1-fComplex)*base.poolS{v}*a;
end
D=base.drive; Q=base.drivePool;
orientations=base.params.orientations;
indices=[find(orientations==0) find(orientations==90)];
assert(numel(indices)==2 && base.params.G50>0);
for t=1:2
    other=setdiff(1:numel(orientations),indices(t));
    absent=D{t}(:,:,:,other);
    assert(all(absent(:)==0),'Opto numerator must retain existing target-only orientation support.');
end
for arrays={X,V,D,Q}
    cells=arrays{1};
    for k=1:2
        assert(all(isfinite(cells{k}(:))) && all(cells{k}(:)>=0));
        assert(isequal(size(cells{k}),size(X{1})));
    end
end
basis=struct('X',{X},'V',{V},'D',{D},'Q',{Q},'G',base.params.G50, ...
    'TargetIndices',indices,'OrientationCount',numel(orientations), ...
    'ChannelElementCount',numel(X{1})/numel(orientations), ...
    'VisualGain',parameters.visualGain,'FComplex',fComplex, ...
    'Definition','Existing frozen C40 coefficients; C0 visual numerator/pool are exactly zero; no empirical inputs.');
end
