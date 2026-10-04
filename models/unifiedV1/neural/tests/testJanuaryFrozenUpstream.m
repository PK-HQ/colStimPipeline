function tests=testJanuaryFrozenUpstream
tests=functiontests(localfunctions);
end
function setupOnce(testCase)
testCase.TestData.Base=buildPhaseV1Encoder();
testCase.TestData.Parameters=struct('visualGain',.9,'gOpto',.0852156428344388,'etaNorm',0);
end
function testExplicitClassAndPhaseMarginal(testCase)
base=testCase.TestData.Base; par=testCase.TestData.Parameters;
fraction=.7; a=par.visualGain*.4;
for eta=[0 6.136021842679357]
    par.etaNorm=eta;
    [signed,state]=observePhaseV1Population(base,fraction,90,40,par,0);
    drive=par.gOpto*base.drive{1};
    complexResponse=(base.complex{2}*a^2+drive)./state.Denominator;
    explicit=fraction*complexResponse;
    for phase=1:4
        simpleResponse=(base.simple{2}(:,:,:,:,phase)*a+drive)./state.Denominator;
        explicit=explicit+(1-fraction)/4*simpleResponse;
    end
    verifyEqual(testCase,state.Population,explicit,'AbsTol',1e-13);
    verifyEqual(testCase,mean(state.Population(:)),mean(explicit(:)),'AbsTol',1e-13);
    preferred90=explicit(:,:,:,base.params.orientations==90);
    preferred0=explicit(:,:,:,base.params.orientations==0);
    verifyEqual(testCase,signed,mean(preferred90(:))-mean(preferred0(:)),'AbsTol',1e-13);
end
end
function testPhysicalZeroAndSharedTargetReference(testCase)
base=testCase.TestData.Base; par=testCase.TestData.Parameters;
for target=[0 90]
    [s0,p0]=observePhaseV1Population(base,.7,0,0,par,target);
    [s90,p90]=observePhaseV1Population(base,.7,90,0,par,target);
    verifyEqual(testCase,p0.Population,p90.Population);
    verifyEqual(testCase,s0,s90);
end
d=frozenUpstreamContrast(base,.7,par);
verifyEqual(testCase,d.Summary.NetDeltaC0(1:2),d.Summary.NetDeltaC0(3:4));
verifyEqual(testCase,d.Summary.SignedDeltaC0(1:2),d.Summary.SignedDeltaC0(3:4));
verifyEqual(testCase,d.UniquePhysicalBaselineCount,3);
verifyEqual(testCase,d.UniquePhysicalPatternedCount,6);
verifyEqual(testCase,d.CombinedNet,mean(d.Summary.NetModulation));
verifyEqual(testCase,d.CombinedTargetAlignedSigned,mean(d.Summary.TargetAlignedSignedModulation));
end
function testZeroOptoMatchedEffects(testCase)
par=testCase.TestData.Parameters; par.gOpto=0; par.etaNorm=10;
d=frozenUpstreamContrast(testCase.TestData.Base,.7,par);
verifyEqual(testCase,d.Summary.NetDeltaC0,zeros(4,1));
verifyEqual(testCase,d.Summary.NetDeltaC40,zeros(4,1));
verifyEqual(testCase,d.Summary.NetModulation,zeros(4,1));
verifyEqual(testCase,d.Summary.TargetAlignedSignedModulation,zeros(4,1));
end
function testEtaZeroNetAndSignedRelationship(testCase)
% At eta=0 opto cannot change the denominator; target drive adds to one
% of 12 orientation channels. Thus target-aligned signed = 12 * net.
par=testCase.TestData.Parameters; par.etaNorm=0;
base=testCase.TestData.Base; d=frozenUpstreamContrast(base,.7,par);
verifyEqual(testCase,d.Summary.TargetAlignedSignedModulation, ...
    numel(base.params.orientations)*d.Summary.NetModulation,'AbsTol',1e-13);
% Increasing nonnegative visual normalization suppresses the same additive drive.
verifyLessThan(testCase,max(d.Summary.NetModulation),0);
verifyLessThan(testCase,max(d.Summary.TargetAlignedSignedModulation),0);
end
