function sweep=sweepUpstreamFeasibility(basis,bounds,gridCount)
%SWEEPUPSTREAMFEASIBILITY Deterministic physical-coordinate grid, NOT a fit.
% Reuse exact factorization and equal integer products, never approximate h.
if nargin<3, gridCount=101; end
validateattributes(gridCount,{'numeric'},{'scalar','integer','>=',3});
assert(isequal(size(bounds),[2 2]) && isequal(bounds(1,:),[0 0]) && all(bounds(2,:)>0));
steps=gridCount-1; index=0:steps;
gain=bounds(2,1)*index/steps; eta=bounds(2,2)*index/steps;
products=index.'*index;
[uniqueProducts,~,group]=unique(products(:));
h=bounds(2,1)*bounds(2,2)*uniqueProducts/steps^2;
n=numel(h); A=zeros(n,4); B=A; SA=A; SB=A; TA=A; OA=A; TB=A; OB=A;
for k=1:n
    f=upstreamContrastFactors(basis,h(k));
    A(k,:)=f.NetA; B(k,:)=f.NetB; SA(k,:)=f.SignedA; SB(k,:)=f.SignedB;
    TA(k,:)=f.TargetA; OA(k,:)=f.OpponentA; TB(k,:)=f.TargetB; OB(k,:)=f.OpponentB;
    if mod(k,100)==0, fprintf('Feasibility factors %d/%d\n',k,n); drawnow; end
end
[gGrid,eGrid]=meshgrid(gain,eta);
g=gGrid(:); product=h(group);
net=-(g.*A(group,:)+product.*B(group,:));
signed=-(g.*SA(group,:)+product.*SB(group,:));
% g=0 is an exactly shared baseline at every eta, not an attenuation condition.
assert(all(all(net(g==0,:)==0)) && all(all(signed(g==0,:)==0)));
netAll=all(net<0,2); signedAll=all(signed>0,2);
both=netAll & signedAll;
combined=mean(net,2)<0 & mean(signed,2)>0;
criteria=["Net negative in all4";"Signed positive in all4";"Both in all4";"Combined mean net-/signed+"];
masks=[netAll signedAll both combined]; counts=sum(masks,1).';
summary=table(criteria,counts,counts/numel(g),counts/nnz(g>0), ...
    'VariableNames',{'Criterion','Count','FractionAllGrid','FractionPositiveGain'});
% Monotone rational bounds on every interval in h, NOT an interpolation:
% A decreases with h; each nonnegative target/opponent B term decreases.
% H=A_target-A_opponent+eta*(B_target-B_opponent), signed=-g*H.
aLower=TA(2:end,:)-OA(1:end-1,:);
bLower=TB(2:end,:)-OB(1:end-1,:);
scale=TA(2:end,:)+OA(1:end-1,:)+bounds(2,2)*(TB(2:end,:)+OB(1:end-1,:));
operations=basis.ChannelElementCount+100;
gamma=operations*eps/(1-operations*eps);
allowance=gamma*scale;
lowerH=aLower+bounds(2,2)*min(bLower,0)-allowance;
combinedLowerH=mean(aLower,2)+bounds(2,2)*min(mean(bLower,2),0)-mean(allowance,2);
certificate=struct('HIntervals',[h(1:end-1) h(2:end)], ...
    'SignedBracketLowerBound',lowerH,'CombinedSignedBracketLowerBound',combinedLowerH, ...
    'ConditionNonpositiveOverDomain',all(lowerH>=0,1), ...
    'CombinedNonpositiveOverDomain',all(combinedLowerH>=0), ...
    'MinimumLowerBound',min(lowerH,[],1),'MinimumCombinedLowerBound',min(combinedLowerH), ...
    'RoundoffAllowanceGamma',gamma,'Intervals',n-1, ...
    'Meaning','Analytic monotone rational bounds verified on fixed encoder coefficients, with conservative positive-sum floating-point allowance. A failed bound is unresolved, not proof of a positive region.');
for condition=find(certificate.ConditionNonpositiveOverDomain)
    assert(all(signed(:,condition)<=0),'Domain certificate contradicts signed grid values.');
end
if certificate.CombinedNonpositiveOverDomain
    assert(all(mean(signed,2)<=0),'Combined domain certificate contradicts grid values.');
end
sweep=struct('Bounds',bounds,'GridCount',gridCount,'GainAxis',gain,'EtaAxis',eta, ...
    'GainGrid',gGrid,'EtaGrid',eGrid,'NetModulation',net,'SignedModulationRaw',signed, ...
    'CombinedNet',mean(net,2),'CombinedSignedRaw',mean(signed,2), ...
    'NetNegativeAll4',netAll,'SignedPositiveAll4',signedAll,'BothAll4',both, ...
    'CombinedBoth',combined,'Summary',summary,'Certificate',certificate, ...
    'SignedPositiveConditionCounts',sum(signed>0,1), ...
    'TotalGridPoints',numel(g),'ZeroGainPoints',nnz(g==0), ...
    'PositiveGainPoints',nnz(g>0),'UniqueProducts',n, ...
    'CoordinateConvention','Uniform physical gOpto1 and etaNorm grid, inclusive bounds. Exact integer-product factor reuse; no empirical magnitude or objective.');
end
