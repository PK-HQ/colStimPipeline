function tests=testJanuaryArchitectureFeasibility
tests=functiontests(localfunctions);
end
function testFactorizationMatchesExistingObserver(testCase)
[base,parameters]=fixture(); fraction=.7;
basis=makeUpstreamContrastBasis(base,fraction,parameters);
for gain=[0 .05 .7]
    for eta=[0 6.136 10]
        parameters.gOpto=gain; parameters.etaNorm=eta;
        d=frozenUpstreamContrast(base,fraction,parameters);
        f=upstreamContrastFactors(basis,gain*eta);
        verifyEqual(testCase,(-gain*f.NetA-gain*eta*f.NetB).', ...
            d.Summary.NetModulation,'AbsTol',1e-12);
        verifyEqual(testCase,(-gain*f.SignedA-gain*eta*f.SignedB).', ...
            d.Summary.TargetAlignedSignedModulation,'AbsTol',1e-12);
    end
end
end
function testGridAndStrictZeroGainClassification(testCase)
[base,parameters]=fixture(); basis=makeUpstreamContrastBasis(base,.7,parameters);
s=sweepUpstreamFeasibility(basis,[0 0;.7 10],7);
repeat=sweepUpstreamFeasibility(basis,[0 0;.7 10],7);
verifyEqual(testCase,s.NetModulation,repeat.NetModulation);
verifyEqual(testCase,s.SignedModulationRaw,repeat.SignedModulationRaw);
verifyEqual(testCase,s.TotalGridPoints,49); verifyEqual(testCase,s.ZeroGainPoints,7);
verifyEqual(testCase,nnz(s.NetNegativeAll4),42);
verifyEqual(testCase,s.BothAll4,s.NetNegativeAll4 & s.SignedPositiveAll4);
verifyEqual(testCase,s.CombinedBoth,mean(s.NetModulation,2)<0 & mean(s.SignedModulationRaw,2)>0);
for k=[1 7 15 33 49]
    parameters.gOpto=s.GainGrid(k); parameters.etaNorm=s.EtaGrid(k);
    d=frozenUpstreamContrast(base,.7,parameters);
    verifyEqual(testCase,s.NetModulation(k,:),d.Summary.NetModulation.','AbsTol',1e-12);
    verifyEqual(testCase,s.SignedModulationRaw(k,:),d.Summary.TargetAlignedSignedModulation.','AbsTol',1e-12);
end
end
function testEtaZeroOrientationCountIdentity(testCase)
[base,parameters]=fixture(); basis=makeUpstreamContrastBasis(base,.7,parameters);
f=upstreamContrastFactors(basis,0);
verifyEqual(testCase,f.SignedA,basis.OrientationCount*f.NetA,'AbsTol',1e-13);
end
function testMonotoneBoundCoversInterior(testCase)
[base,parameters]=fixture(); basis=makeUpstreamContrastBasis(base,.7,parameters);
s=sweepUpstreamFeasibility(basis,[0 0;.7 10],5);
certificate=s.Certificate;
for k=1:certificate.Intervals
    h=mean(certificate.HIntervals(k,:)); f=upstreamContrastFactors(basis,h);
    for eta=[h/.7 10]
        actual=f.SignedA+eta*f.SignedB;
        verifyGreaterThanOrEqual(testCase,actual,certificate.SignedBracketLowerBound(k,:)-1e-12);
        verifyGreaterThanOrEqual(testCase,mean(actual),certificate.CombinedSignedBracketLowerBound(k)-1e-12);
    end
end
end
function testSharedNormalizationDoesNotAloneFixSignedSign(testCase)
% Algebraic counterexample only, not the actual Unified V1 RF/normalizer.
% Nonpositive target/opponent losses can yield a positive signed difference.
shape=[2 2 2 2]; X=ones(shape)*.1; X(:,:,:,2)=2.6;
D=zeros(shape); D(:,:,:,1)=1;
basis=struct('X',{{X,X}},'V',{{ones(shape),ones(shape)}}, ...
    'D',{{D,flip(D,4)}},'Q',{{ones(shape),ones(shape)}},'G',1, ...
    'TargetIndices',[1 2],'OrientationCount',2,'ChannelElementCount',8);
f=upstreamContrastFactors(basis,1);
net=-.1*f.NetA-f.NetB; signed=-.1*f.SignedA-f.SignedB;
verifyLessThan(testCase,net(1),0);
verifyGreaterThan(testCase,signed(1),0);
end
function [base,parameters]=fixture()
q=reshape(1:36,[2 3 2 3])/36;
base=struct('params',struct('PowerN',1,'G50',.2,'orientations',[0 45 90]));
base.complex={.1+q,.1+flip(q,4)};
base.simple={cat(5,.1+q,.2+q,.3+q,.4+q), ...
    cat(5,.4+flip(q,4),.3+flip(q,4),.2+flip(q,4),.1+flip(q,4))};
base.poolC={.2+q/2,.2+flip(q,4)/2};
base.poolS={.1+q/3,.1+flip(q,4)/3};
D=zeros(size(q)); D(:,:,:,1)=.4+reshape(1:12,[2 3 2])/12;
base.drive={D,flip(D,4)};
base.drivePool={.1+q/4,.1+flip(q,4)/4};
parameters=struct('visualGain',.8,'gOpto',.05,'etaNorm',6.136);
end
