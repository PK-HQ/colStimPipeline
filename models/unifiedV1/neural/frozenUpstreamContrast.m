function diagnostic=frozenUpstreamContrast(base,fComplex,parameters)
%FROZENUPSTREAMCONTRAST Matched physical C0/C40 effects; no fit or decoder.
% Net = uniform mean of the existing post-normalization 4-D Population.
% Signed = existing preferred90-minus-preferred0 observer, target aligned.
% One baseline C0 and one patterned C0 per target; nominal V is absent at C0.
visual=[0;0;90;90]; target=[0;90;0;90]; aligned=2*(target==90)-1;
baselineNet=zeros(3,1); baselineSigned=baselineNet;
baselineInputs=[0 0;0 40;90 40];
for j=1:3
    [baselineSigned(j),state]=observePhaseV1Population(base,fComplex, ...
        baselineInputs(j,1),baselineInputs(j,2),parameters,[]);
    baselineNet(j)=mean(state.Population(:));
end
zeroNet=zeros(2,1); zeroSigned=zeroNet;
for t=1:2
    [signed,state]=observePhaseV1Population(base,fComplex,0,0,parameters,90*(t-1));
    zeroNet(t)=mean(state.Population(:))-baselineNet(1);
    zeroSigned(t)=signed-baselineSigned(1);
end
highNet=zeros(4,1); highSigned=highNet;
for j=1:4
    [signed,state]=observePhaseV1Population(base,fComplex,visual(j),40,parameters,target(j));
    b=2+(visual(j)==90);
    highNet(j)=mean(state.Population(:))-baselineNet(b);
    highSigned(j)=signed-baselineSigned(b);
end
t=1+(target==90);
lowNet=zeroNet(t); lowSigned=zeroSigned(t);
netMod=highNet-lowNet;
signedMod=aligned.*(highSigned-lowSigned);
assert(all(isfinite([netMod;signedMod])));
summary=table(visual,target,lowNet,highNet,netMod,lowSigned,highSigned,signedMod, ...
    'VariableNames',{'VisualOrientation','TargetOrientation','NetDeltaC0','NetDeltaC40', ...
    'NetModulation','SignedDeltaC0','SignedDeltaC40','TargetAlignedSignedModulation'});
diagnostic=struct('Summary',summary,'BaselineInputs',baselineInputs, ...
    'BaselineNet',baselineNet,'BaselineSigned',baselineSigned, ...
    'C0TargetNet',zeroNet,'C0TargetSigned',zeroSigned, ...
    'CombinedNet',mean(netMod),'CombinedTargetAlignedSigned',mean(signedMod), ...
    'Parameters',parameters,'FComplex',fComplex, ...
    'Definition','Uniform full-grid post-normalization population mean; exact existing class/phase marginal. No behavioral weights or net calibration.', ...
    'UniquePhysicalBaselineCount',3,'UniquePhysicalPatternedCount',6);
end
