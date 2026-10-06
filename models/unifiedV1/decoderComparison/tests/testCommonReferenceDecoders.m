function tests=testCommonReferenceDecoders
tests=functiontests(localfunctions);
end
function setupOnce(testCase)
folder=fileparts(fileparts(mfilename('fullpath')));model=fileparts(folder);repo=fileparts(fileparts(model));
addpath(folder,model);state=loadCommonReferenceUpstream();
testCase.TestData=struct('State',state,'Folder',folder,'Repo',repo);
end
function testExactReferenceAndPrimaryState(testCase)
s=testCase.TestData.State;
verifyEqual(testCase,s.Cluster2Reference,[.0284914350460654 1.0436616252684185 6.136021842679357 .70]);
verifyEqual(testCase,s.MATField,'result.FrozenFullParameters');
verifyEqual(testCase,s.SourceSHA256,'a6f32180ffdcb4ee753ebe9a2796d81cb11f88991d9433a1254cafdb62eaed6f');
end
function testRejectsAlternateStateSource(testCase)
p=[tempname '.mat'];fid=fopen(p,'w');fprintf(fid,'ineligible sensitivity donor');fclose(fid);
cleanup=onCleanup(@() delete(p));
verifyError(testCase,@() loadCommonReferenceUpstream(p),'unifiedV1:decoder:DonorHash');
end
function testIdenticalUpstreamAcrossFamiliesAndNoiseSeparation(testCase)
s=testCase.TestData.State;families={'Columnar','FeatureSF','FeatureSFPhase'};
for m=1:3
    perFamily=struct('Decoder',families{m},'Frozen',s,'sigmaRel',[.5 1 2]*m);
    verifyEqual(testCase,perFamily.Frozen.UpstreamParameters,s.FullFrozenParameters([1:3 7:10]));
    verifyEqual(testCase,commonDecoderHash([perFamily.Frozen.UpstreamParameters s.FComplex]),s.UpstreamStateSHA256);
end
end
function testKnownThreeNoiseRecovery(testCase)
x=[-2;-1;-.4;.3;.8;1.5;2.3];truth=[.25 .75 1.25];dv=repmat(x,3,1);n=repmat(100000,numel(dv),1);cluster=repelem((1:3)',numel(x));k=n;
for c=1:3,use=cluster==c;k(use)=round(n(use).*(.5*erfc(-dv(use)/truth(c)/sqrt(2))));end
fit=fitCommonDecoderNoise(dv,k,n,cluster,1,[.01 100]);
verifyEqual(testCase,fit.sigmaRel,truth,'AbsTol',2e-4);verifyEqual(testCase,fit.FreeParameterCount,3);
verifyEqual(testCase,fit.UpstreamFreeParameterCount,0);
end
function testUpperBoundaryRetained(testCase)
dv=-ones(12,1);cluster=repelem((1:3)',4);n=100*ones(12,1);k=n;
fit=fitCommonDecoderNoise(dv,k,n,cluster,1,[.01 100]);
verifyEqual(testCase,fit.sigmaRel,[100 100 100],'AbsTol',1e-10);
verifyTrue(testCase,all(fit.BoundHits));
end
function testRejectsFabricatedCounts(testCase)
verifyError(testCase,@() fitCommonDecoderNoise(ones(3,1),[.5;1;1],ones(3,1),(1:3)',1,[.01 100]),'unifiedV1:decoder:Counts');
end
function testRawOrientationTargetMappingMatchesExistingPredictor(testCase)
base=buildPhaseV1Encoder();s=testCase.TestData.State;cache=buildPhaseV1Cache(base,s.FComplex,'FeatureSFPhase');
PowerCluster=repmat(2,6,1);ContrastPercent=[0;40;40;0;40;40];NominalVisualOrientation=[0;0;0;90;90;90];
Pattern=["baseline";"O0";"O90";"baseline";"O0";"O90"];
t=table(PowerCluster,ContrastPercent,NominalVisualOrientation,Pattern);
dv=commonDecoderForwardRows(cache,t,s);q=s.FullFrozenParameters;
par=struct('visualGain',q(2),'gOpto',q(8),'etaNorm',q(10),'sigma',1);
[~,d]=predictPhaseV1(cache,[0 40],par);
expected=[d.signedDV(1,1,1);d.signedDV(2,2,1);d.signedDV(3,2,1); ...
    d.signedDV(1,1,2);d.signedDV(3,2,2);d.signedDV(2,2,2)];
verifyEqual(testCase,dv,expected,'AbsTol',1e-12);
end
function testDataset42AndActualTrialCounts(testCase)
folder=fullfile(testCase.TestData.Repo,'outputs','unifiedV1Phase','common-reference-decoder-comparison','dataset');
b=readtable(fullfile(folder,'behaviorBlocks.csv'));t=readtable(fullfile(folder,'behaviorObservations.csv'));
verifyEqual(testCase,height(b),42);verifyEqual(testCase,nnz(b.PowerCluster==1),9);verifyEqual(testCase,nnz(b.PowerCluster==2),17);verifyEqual(testCase,nnz(b.PowerCluster==3),16);
verifyEqual(testCase,numel(unique(string(t.ObservationID))),height(t));verifyEqual(testCase,sum(t.TrialCount),11801);
verifyTrue(testCase,all(strcmp(b.Chamber,'L')));verifyEqual(testCase,nnz(t.SharedBaseline),128);
end
