function tests = testJanuaryForwardBridge
tests=functiontests(localfunctions);
end
function setupOnce(t)
t.TestData.Path=path; neural=fileparts(fileparts(mfilename('fullpath')));
addpath(neural,fileparts(neural));
end
function teardownOnce(t)
path(t.TestData.Path);
end
function testDatasetPreservesNativeObservation(t)
o=fixtureObservation(); d=prepareJanuaryNeuralDataset(o);
verifyEqual(t,d.Maps,o.Behavior.Maps); verifyEqual(t,d.Mask,o.SessionMask);
verifyEqual(t,height(d.Conditions),22); verifyEqual(t,d.Conditions.DataTrialSlices,o.Behavior.DataTrialSlices);
verifyEqual(t,d.Conditions.TSTrials,o.Behavior.TSTrials);
verifyEqual(t,d.Conditions.NormalizedProjection,o.DiagnosticProjection.Normalized);
verifyEqual(t,d.Conditions.PatternedInput(1:2),["off";"off"]);
verifyEqual(t,d.Conditions.PatternedInput(3:end),repmat("active-pattern",20,1));
verifyTrue(t,all(isnan(d.Conditions.TargetOrientation)));
verifyEqual(t,nnz(d.Conditions.FullyRepresentable),2);
verifyEqual(t,d.Conditions.BaselineIdentity,repmat("unresolved",22,1));
end
function testExplicitTargetOnly(t)
o=fixtureObservation(); o.SavedConditions.OptoTargetOrientation=90*ones(22,1);
d=prepareJanuaryNeuralDataset(o);
verifyEqual(t,nnz(d.Conditions.FullyRepresentable),22);
verifyEqual(t,d.Conditions.TargetIdentity(3:end),repmat("T90",20,1));
verifyTrue(t,all(isnan(d.Conditions.TargetOrientation(1:2))));
end
function testDatasetRejectsIncompatibleVisuals(t)
o=fixtureObservation(); o.SavedConditions.GaborSF(5)=4;
d=prepareJanuaryNeuralDataset(o); verifyFalse(t,d.Conditions.VisualRepresentable(5));
o.RunID='20230906R2'; verifyError(t,@() prepareJanuaryNeuralDataset(o),'unifiedV1:neural:WrongJanuaryRun');
end
function testCachePopulationEquivalence(t)
b=fixtureBase(); par=struct('visualGain',.4,'gOpto',.3,'etaNorm',.7,'sigma',.5);
cache=buildPhaseV1Cache(b,.7,'Columnar');
[~,detail]=predictPhaseV1(cache,[20 40],par,2);
w=b.spatialEnvelope.*repmat(reshape(-cosd(2*b.params.orientations),1,1,1,[]), ...
    3,3,numel(b.params.spatialFrequencies),1);
for v=1:2
    for j=1:2
        contrast=[20 40]; [~,state]=observePhaseV1Population(b,.7,90*(v-1),contrast(j),par,90*(v-1));
        exactDV=sum(w(:).*state.Population(:))/numel(w);
        verifyEqual(t,exactDV,detail.DV(2,j,v),'AbsTol',1e-12);
    end
end
end
function testOpponentSignAndClassBoundary(t)
b=fixtureBase(); p=struct('visualGain',1,'gOpto',.5,'etaNorm',.6);
for fraction=[0 .7 1]
    verifyLessThan(t,observePhaseV1Population(b,fraction,0,40,p,[]),0);
    verifyGreaterThan(t,observePhaseV1Population(b,fraction,90,40,p,[]),0);
end
verifyLessThan(t,observePhaseV1Population(b,.7,0,0,p,0),0);
verifyGreaterThan(t,observePhaseV1Population(b,.7,0,0,p,90),0);
verifyEqual(t,observePhaseV1Population(b,.7,0,0,p,[]),0);
end
function testNoTargetExcludesOptoParameters(t)
b=fixtureBase(); p=struct('visualGain',.2,'gOpto',0,'etaNorm',0);
a=observePhaseV1Population(b,.7,90,40,p,[]);
p.gOpto=500; p.etaNorm=10;
verifyEqual(t,observePhaseV1Population(b,.7,90,40,p,[]),a);
verifyError(t,@() observePhaseV1Population(b,.7,45,40,p,[]),'unifiedV1:neural:UnsupportedVisual');
verifyError(t,@() observePhaseV1Population(b,.7,90,40,p,45),'unifiedV1:neural:UnsupportedTarget');
end
function testFrozenCheckpointMapping(t)
result.status='complete'; result.config=struct('PrimaryFComplex',.7,'PrimaryDecoders',{{'Columnar','FeatureSF','FeatureSFPhase'}});
result.clusters=struct('blocks',2,'clusterID',1);
fit=struct('decoder','Columnar','fComplex',.7,'status','complete','exitflag',1, ...
    'baselineExitflag',[1 1 1],'parameters',1:10,'baselineParameters',1:6, ...
    'checkpoint','existing-optocheckpoint','baselineCheckpoint','existing-baseline');
result.best=cell(3,1);
for k=1:3, fit.decoder=result.config.PrimaryDecoders{k}; result.best{k}=fit; end
analysisBlockID=[1;3];
% Real metadata also contain empty records and aggregate multi-run vectors.
datastruct=struct('date',{'','20240126','20240126','20240126','20240125'}, ...
    'run',{[],[5 6 7 8 9],'4',5,4});
f1=[tempname '.mat']; f2=[tempname '.mat'];
cleanup=onCleanup(@() removeFiles(f1,f2));
save(f1,'result'); save(f2,'analysisBlockID','datastruct');
context=loadJanuaryPhaseV1Checkpoint(f1,f2);
verifyEqual(t,context.SessionID,3);
verifyEqual(t,context.BlockIndex,2); verifyEqual(t,context.ClusterID,1);
verifyEqual(t,numel(context.Cases),3); verifyEqual(t,context.Cases(1).FullFrozenParameters,1:10);
verifyEqual(t,context.Cases(1).Parameters,struct('visualGain',1,'gOpto',7,'etaNorm',10));
% An explicit numeric scalar run is supported; duplicate exact R4 is rejected.
datastruct(3).run=4; save(f2,'analysisBlockID','datastruct');
context=loadJanuaryPhaseV1Checkpoint(f1,f2); verifyEqual(t,context.SessionID,3);
datastruct(4).run=4; save(f2,'analysisBlockID','datastruct');
verifyError(t,@() loadJanuaryPhaseV1Checkpoint(f1,f2),'unifiedV1:neural:JanuarySession');
end
function testDescriptiveTiesAndConstantModel(t)
tableIn=table(repmat("Columnar",4,1),repmat("fully-represented",4,1), ...
    [0;0;90;90],true(4,1),[1;2;2;3],[1;2;3;4],[1;2;3;4], ...
    'VariableNames',{'ParameterDonor','ComparisonScope','GaborOrt','VisualRepresentable', ...
    'NormalizedProjection','MatchedModelObservable','VisualOnlyCounterfactual'});
d=summarizeJanuaryForwardComparison(tableIn);
verifyEqual(t,d.Pearson(1),3/sqrt(10),'AbsTol',1e-12);
verifyEqual(t,d.Spearman(1),3/sqrt(10),'AbsTol',1e-12);
verifyTrue(t,isnan(d.Pearson(2)));
tableIn.MatchedModelObservable(:)=0; d=summarizeJanuaryForwardComparison(tableIn);
verifyTrue(t,isnan(d.Pearson(1))); verifyTrue(t,isnan(d.SignAgreementFraction(1)));
end
function b=fixtureBase()
p=buildUnifiedV1Params(); p.nPixels=3; p.spatialFrequencies=[1 2]; p.orientations=[0 90]; p.G50=.1;
z=ones(3,3,2,2); b=struct('params',p,'complex',{{}},'simple',{{}}, ...
    'poolC',{{}},'poolS',{{}},'drive',{{}},'drivePool',{{}},'spatialEnvelope',ones(3));
for v=1:2
    C=z; C(:,:,:,v)=2; b.complex{v}=C;
    S=repmat(C,1,1,1,1,4); S(:,:,:,:,2)=S(:,:,:,:,2)*.5;
    b.simple{v}=S; b.poolC{v}=z*.3; b.poolS{v}=z*.2;
    D=z*0; D(:,:,:,v)=.2; b.drive{v}=D; b.drivePool{v}=z*.1;
end
end
function o=fixtureObservation()
c=(1:22)'; o=struct('RunID','20240126R4','SessionMask',true(512), ...
    'SessionReferenceMap',ones(512),'Reference',struct(),'Registration',struct(), ...
    'TrialIndex',table(c),'Sources',struct());
meta=table(c,repmat([zeros(11,1);90*ones(11,1)],1,1),repmat(8,22,1), ...
    repmat("O090-filename-does-not-establish-target",22,1), ...
    'VariableNames',{'SavedConditionIndex','GaborOrt','StimCon','ProjImg'});
meta.StimCon(1:2)=0;
slices=arrayfun(@(x) x,c,'UniformOutput',false);
o.Behavior=struct('Maps',zeros(512,512,22),'ConditionMetadata',meta, ...
    'TrialCount',ones(22,1),'DataTrialSlices',{slices},'TSTrials',{slices});
o.DiagnosticProjection=table(c,c/100,c/200,'VariableNames', ...
    {'SavedConditionIndex','Unnormalized','Normalized'});
o.SavedConditions=struct('ProjImgGain',[0 0 repmat(100,1,20)], ...
    'GaborSF',2*ones(22,1),'GaborPhase',zeros(22,1));
end
function removeFiles(varargin)
for k=1:nargin, if exist(varargin{k},'file'), delete(varargin{k}); end; end
end
