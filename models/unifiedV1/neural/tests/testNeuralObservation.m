function tests = testNeuralObservation
% Synthetic observation tests require Image Processing Toolbox; no animal data.
tests = functiontests(localfunctions);
end
function setupOnce(t)
t.TestData.OriginalPath=path;
addpath(fileparts(fileparts(mfilename('fullpath'))));
end
function teardownOnce(t)
path(t.TestData.OriginalPath);
end
function testIdentity(t)
A=reshape(-12:12,5,5); roi=false(5); roi(2:4,2:4)=true;
[W,mask,r]=registerNeuralReference(A,roi,affine2d(eye(3)),[5 5]);
verifyEqual(t,W,A); verifyEqual(t,mask,roi);
verifyEqual(t,r.TransformMatrix,eye(3));
end
function testTranslationDirection(t)
A=zeros(7,8); A(3,3)=9; roi=false(size(A)); roi(3,3)=true;
T=affine2d([1 0 0;0 1 0;2 1 1]);
[W,mask]=registerNeuralReference(A,roi,T,size(A));
verifyEqual(t,W(4,5),9); verifyTrue(t,mask(4,5));
verifyEqual(t,nnz(mask),1); verifyFalse(t,mask(2,1));
verifyTrue(t,isnan(W(1,1)));
end
function testNearestMask(t)
A=reshape(1:42,6,7); roi=false(6,7); roi(2:4,3:5)=true;
T=affine2d([1 0 0;0 1 0;0.4 0.3 1]);
[W,mask]=registerNeuralReference(A,roi,T,[6 7]);
expected=imwarp(roi,T,'nearest','OutputView',imref2d([6 7]),'FillValues',0);
verifyClass(t,mask,'logical'); verifyEqual(t,mask,expected & isfinite(W));
verifyEqual(t,mask,roi);
verifyNotEqual(t,W(3,4),A(3,4));
end
function testLabelLookupAndSign(t)
R=cat(3,8*ones(2),2*ones(2),-5*ones(2));
[W,r]=buildOrientationOpponentMap(R,[90 45 0]);
verifyEqual(t,W,13*ones(2)); verifyEqual(t,r.ZeroIndex,3); verifyEqual(t,r.NinetyIndex,1);
R(:,:,1)=-8; verifyEqual(t,buildOrientationOpponentMap(R,[90 45 0]),-3*ones(2));
end
function testMissingAndAmbiguousOrientation(t)
verifyError(t,@() buildOrientationOpponentMap(ones(2,2,2),[0 45]),'unifiedV1:neural:MissingOrientation');
verifyError(t,@() buildOrientationOpponentMap(ones(2,2,2),[45 90]),'unifiedV1:neural:MissingOrientation');
verifyError(t,@() buildOrientationOpponentMap(ones(2,2,3),[0 90 90]),'unifiedV1:neural:AmbiguousOrientation');
end
function testMaskedAndNormalizedProjection(t)
W=[2 -3;100 NaN]; mask=logical([1 1;0 0]);
M=cat(3,[4 2;NaN 1e6],[-4 -2;0 0]);
p=projectNeuralConditions(M,W,mask);
verifyEqual(t,p.Unnormalized,[2;-2]); verifyEqual(t,p.Normalized,[0.4;-0.4]);
verifyEqual(t,p.Properties.UserData.WeightAbsoluteSum,5);
verifyEqual(t,p.Properties.UserData.PixelCount,2);
end
function testNaNAndZeroMass(t)
p=projectNeuralConditions([NaN 2;3 4],ones(2),true(2));
verifyTrue(t,isnan(p.Unnormalized)); verifyTrue(t,isnan(p.Normalized));
verifyError(t,@() projectNeuralConditions(ones(2),zeros(2),true(2)),'unifiedV1:neural:ZeroWeightMass');
verifyError(t,@() projectNeuralConditions(ones(2),ones(2),false(2)),'unifiedV1:neural:InvalidMask');
verifyError(t,@() projectNeuralConditions(ones(2),nan(2),true(2)),'unifiedV1:neural:NonfiniteWeights');
end
function testRegistrationGuards(t)
verifyError(t,@() registerNeuralReference(ones(2),true(2),eye(3),[2 2]),'unifiedV1:neural:InvalidTransform');
verifyError(t,@() registerNeuralReference(ones(2),true(2),affine2d(eye(3)),[2 0]),'unifiedV1:neural:InvalidGrid');
verifyError(t,@() registerNeuralReference(ones(2),true(2),affine2d([1 0 0;0 1 0;10 0 1]),[2 2]),'unifiedV1:neural:EmptyMask');
end
function testFullObservationRetainsMapsAndConditions(t)
TS.Trial=repmat(struct('CurrCond',1,'Outcome',-10,'FlagOIBLK',1),3,1);
TS.Trial(3).CurrCond=2;
TS.Header.Index=struct('iBLKTrial',[1 2 3],'iValidBLKCond',{{[2 1],3,[]}}, ...
    'iValidBLKTrialCond',{{[2 1],3,[]}});
TS.Header.Conditions=struct('TypeCond',[3 3 3],'GaborOrt',[0 90 0], ...
    'StimCon',[16 16 0],'ProjImg',{{'exact-A','exact-B','exact-C'}});
D=reshape(1:12,2,2,3); R=cat(3,zeros(2),ones(2));
o=buildJanuaryNeuralObservation(D,TS,R,[0 90],true(2),affine2d(eye(3)),[2 2]);
verifyEqual(t,o.Behavior.Maps(:,:,1),mean(D(:,:,1:2),3));
verifyEqual(t,o.Behavior.Maps(:,:,2),D(:,:,3));
verifyTrue(t,all(isnan(reshape(o.Behavior.Maps(:,:,3),[],1))));
verifyEqual(t,o.Behavior.TrialCount,[2;1;0]);
verifyEqual(t,o.Behavior.DataTrialSlices{1},[2;1]);
verifyEqual(t,o.Behavior.TSTrials{1},[2;1]);
verifyEqual(t,o.Behavior.ConditionMetadata.GaborOrt,[0;90;0]);
verifyEqual(t,o.Behavior.ConditionMetadata.StimCon,[16;16;0]);
verifyEqual(t,o.DiagnosticProjection.Normalized(1),mean(reshape(o.Behavior.Maps(:,:,1),[],1)));
verifyTrue(t,isnan(o.DiagnosticProjection.Normalized(3)));
end
