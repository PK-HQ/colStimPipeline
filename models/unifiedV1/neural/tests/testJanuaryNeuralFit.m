function tests=testJanuaryNeuralFit
tests=functiontests(localfunctions);
end
function testIdentifiableNestedOptimum(testCase)
x=[1;2;3;4;-1;-2;-3;-4]; z=[1;-1;1;-1;1;-1;1;-1];
evaluate=@(p) x*p(1)+z*p(2);
observed=evaluate([2 3]);
fit=fitJanuaryNestedModels(evaluate,observed,eye(8),[1 1],[0 0;5 5],9);
verifyEqual(testCase,fit.Models(1).Parameters,[1 1]);
verifyEqual(testCase,fit.Models(2).Parameters(2),1);
verifyEqual(testCase,fit.Models(3).Parameters(1),1);
verifyEqual(testCase,fit.Models(4).Parameters,[2 3],'AbsTol',1e-4);
verifyLessThan(testCase,fit.Models(4).Objective,1e-7);
verifyGreaterThan(testCase,max(fit.GProfile.Objective),1);
verifyGreaterThan(testCase,max(fit.EtaProfile.Objective),1);
end
function testBoundaryAndRidge(testCase)
x=(1:8)'; evaluate=@(p) x*(p(1)+p(2));
fit=fitJanuaryNestedModels(evaluate,x*7,eye(8),[1 1],[0 0;5 5],9);
verifyLessThan(testCase,fit.Models(4).Objective,1e-7);
verifyEqual(testCase,sum(fit.Models(4).Parameters),7,'AbsTol',1e-4);
verifyGreaterThan(testCase,nnz(fit.GProfile.Objective<1e-7),2);
verifyGreaterThan(testCase,nnz(fit.EtaProfile.Objective<1e-7),2);
fit=fitJanuaryNestedModels(@(p) x*p(1),x*7,eye(8),[1 1],[0 0;5 5],9);
verifyEqual(testCase,fit.Models(2).Parameters(1),5,'AbsTol',1e-6);
verifyEqual(testCase,fit.Models(4).Parameters(1),5,'AbsTol',1e-6);
end
function testGaussianObjective(testCase)
x=(1:8)'; z=(-1).^(1:8)';
L=diag((1:8)/10); evaluate=@(p) x*p(1)+z*p(2);
observed=evaluate([2 3])+sin((1:8)');
fit=fitJanuaryNestedModels(evaluate,observed,L,[1 1],[0 0;5 5],9);
for k=1:4
    r=fit.Models(k).Prediction-observed;
    verifyEqual(testCase,fit.Models(k).Objective,sum((L\r).^2),'AbsTol',1e-9);
    verifyEqual(testCase,fit.Models(k).SSE,sum(r.^2),'AbsTol',1e-9);
end
end
function testSavedValidBootstrapAndSharedBaseline(testCase)
folder=tempname; mkdir(folder); cleanup=onCleanup(@() rmdir(folder,'s'));
r2file=fullfile(folder,'r2.mat'); r4file=fullfile(folder,'r4.mat');
W=zeros(512); W(1,1)=1; W(2,1)=-.25; mask=W~=0;
[DataTrial,idx,expected]=fixture(4,3);
save(r2file,'DataTrial');
baseline=struct('Source',r2file,'TrialIndex',idx,'ReferenceMap',W, ...
    'ReferenceMask',mask,'NormalizedProjection',expected);
[DataTrial,idx,expected4]=fixture(8,4); save(r4file,'DataTrial'); clear DataTrial
observation=struct('Behavior',struct('Source',r4file),'TrialIndex',idx, ...
    'SessionReferenceMap',W,'SessionMask',mask, ...
    'DiagnosticProjection',table(expected4,'VariableNames',{'Normalized'}));
b=repelem((1:4)',2); o=(1:8)';
t=table(o,b,repmat(["T0";"T90"],4,1),repelem([0;0;90;90],2), ...
    repelem([0;40;0;40],2),expected4-expected(b),repmat(3,8,1),repmat(4,8,1), ...
    'VariableNames',{'R4Condition','R2Condition','Target','VisualOrientation', ...
    'Contrast','EmpiricalDelta','BaselineTrialCount','OptoTrialCount'});
linkage=struct('Baseline',baseline,'R4Observation',observation,'EmpiricalMatchedDifferences',t);
boot=bootstrapJanuaryNeuralDeltas(linkage,2000,123);
repeat=bootstrapJanuaryNeuralDeltas(linkage,2000,123);
verifyEqual(testCase,boot.Deltas,repeat.Deltas);
verifyEqual(testCase,boot.Summary.EmpiricalDelta,t.EmpiricalDelta);
verifyTrue(testCase,all(boot.Summary.BootstrapSE>0));
verifyGreaterThan(testCase,boot.Covariance(1,2),0);
verifyEqual(testCase,boot.BaselineSlices{1},(1:3)');
verifyEqual(testCase,numel(boot.OptoSlices{1}),4);
verifyTrue(testCase,all(abs(boot.Deltas(:))<1));
verifyTrue(testCase,boot.UseUncertaintyWeighting);
end
function [data,idx,expected]=fixture(nCond,nTrial)
% Last physical slice is deliberately invalid and has extreme values.
n=nCond*nTrial; data=zeros(512,512,n+1,'single');
for c=1:nCond
    for j=1:nTrial
        k=(c-1)*nTrial+j; data(1,1,k)=single(.01*c+.002*j);
        data(2,1,k)=single(-.005*c+.001*j^2);
    end
end
data(:,:,end)=1000;
idx=table((1:n+1)',(101:101+n)',[true(n,1);false], ...
    [repelem((1:nCond)',nTrial);NaN],[repmat((1:nTrial)',nCond,1);NaN], ...
    'VariableNames',{'DataTrialSlice','TSTrial','IsValid','ValidConditionIndex','ValidConditionPosition'});
expected=zeros(nCond,1);
for c=1:nCond
    k=(c-1)*nTrial+(1:nTrial);
    expected(c)=mean((double(reshape(data(1,1,k),[],1))-.25*double(reshape(data(2,1,k),[],1)))/1.25);
end
end
