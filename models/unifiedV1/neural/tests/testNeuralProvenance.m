function tests = testNeuralProvenance
% Isolated synthetic tests: no animal files, image products, or legacy helpers.
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testCase.TestData.OriginalPath = path;
addpath(fileparts(fileparts(mfilename('fullpath'))));
end

function teardownOnce(testCase)
path(testCase.TestData.OriginalPath);
end

function testRun2StyleExclusion(testCase)
physical = [1:190,303:372];
conditions = mod(0:259,26)+1;
conditions([13,191]) = conditions([191,13]);
valid = setdiff(1:260,191);
TS = makeTS(physical,conditions,26,valid);
TS.Trial(303).Outcome = 11;
TS.Header.Index.iBLKRemove = 191;
TS.Header.Index.iBLKOutlier = 191;
idx = buildNeuralTrialIndex(TS,260);
verifyEqual(testCase,height(idx),260);
verifyEqual(testCase,nnz(idx.IsValid),259);
verifyEqual(testCase,idx.TSTrial(191),303);
verifyFalse(testCase,idx.IsValid(191));
verifyEqual(testCase,idx.SavedConditionIndex(191),13);
verifyTrue(testCase,isnan(idx.ValidConditionIndex(191)));
base = reshape(1:6,2,3)/100;
DataTrial = base + reshape((1:260)/1000,1,1,[]);
DataTrial(:,:,191) = 1e8;
avg = averageNeuralConditions(DataTrial,idx,'RunID',"20230906R2-fixture",'BlockIndex',25);
counts = 10*ones(26,1); counts(13) = 9;
verifyEqual(testCase,avg.TrialCount,counts);
verifyEqual(testCase,sum(avg.TrialCount),259);
verifyEqual(testCase,avg.RunID,"20230906R2-fixture");
verifyEqual(testCase,avg.BlockIndex,25);
for c = 1:26
    expectedSlices = find(conditions==c & (1:260)~=191)';
    verifyEqual(testCase,avg.DataTrialSlices{c},expectedSlices);
    verifyEqual(testCase,avg.TSTrials{c},physical(expectedSlices)');
    verifyEqual(testCase,avg.Maps(:,:,c),base+mean(expectedSlices)/1000,'AbsTol',1e-12);
end
end

function testSavedValidityOverridesOutcome(testCase)
TS = makeTS([2 3 5 6 8],[1 1 1 2 2],2,[1 3 5],[-10 -11 10 11 -10]);
idx = buildNeuralTrialIndex(TS,5);
verifyEqual(testCase,idx.IsValid,[true;false;true;false;true]);
verifyEqual(testCase,idx.Outcome,[-10;-11;10;11;-10]);
verifyEqual(testCase,idx.TSTrial,[2;3;5;6;8]);
data = repmat(reshape([1 1000 3 1000 5],1,1,[]),2,2,1);
avg = averageNeuralConditions(data,idx);
verifyEqual(testCase,avg.TrialCount,[2;1]);
verifyEqual(testCase,avg.Maps(:,:,1),2*ones(2));
verifyEqual(testCase,avg.Maps(:,:,2),5*ones(2));
end

function testPhysicalCountMismatch(testCase)
TS = makeTS(1:3,[1 1 2],2,1:3);
verifyError(testCase,@() buildNeuralTrialIndex(TS,4),'unifiedV1:neural:SliceCountMismatch');
end

function testDuplicatePhysicalTrial(testCase)
TS = makeTS(1:3,[1 1 2],2,1:3);
TS.Header.Index.iBLKTrial = [1 1 3];
verifyError(testCase,@() buildNeuralTrialIndex(TS,3),'unifiedV1:neural:DuplicatePhysicalTrial');
end

function testInvalidPhysicalMapping(testCase)
TS = makeTS(1:3,[1 1 2],2,1:3);
for bad = {[1 2.5 3],[0 2 3],[1 2 4]}
    TS.Header.Index.iBLKTrial = bad{1};
    verifyError(testCase,@() buildNeuralTrialIndex(TS,3),'unifiedV1:neural:InvalidPhysicalMap');
end
TS.Header.Index.iBLKTrial = [2 1 3];
verifyError(testCase,@() buildNeuralTrialIndex(TS,3),'unifiedV1:neural:NonChronologicalMap');
end

function testInvalidValidSlice(testCase)
TS = makeTS(1:3,[1 1 2],2,1:3);
for bad = {[0 2],[1 4],[1 1.5]}
    TS.Header.Index.iValidBLKCond{1} = bad{1};
    verifyError(testCase,@() buildNeuralTrialIndex(TS,3),'unifiedV1:neural:InvalidValidSlice');
end
end

function testDuplicateValidMembership(testCase)
TS = makeTS(1:3,[1 1 2],2,1:3);
TS.Header.Index.iValidBLKCond{2} = [1 3];
TS.Header.Index.iValidBLKTrialCond{2} = [1 3];
verifyError(testCase,@() buildNeuralTrialIndex(TS,3),'unifiedV1:neural:DuplicateValidSlice');
end

function testConditionVectorDisagreement(testCase)
TS = makeTS(1:3,[1 1 2],2,1:3);
TS.Header.Index.iValidBLKTrialCond{1} = [2 1];
verifyError(testCase,@() buildNeuralTrialIndex(TS,3),'unifiedV1:neural:ConditionVectorMismatch');
end

function testConditionSourceDisagreement(testCase)
TS = makeTS(1:3,[1 1 2],2,1:3);
TS.Trial(1).CurrCond = 2;
verifyError(testCase,@() buildNeuralTrialIndex(TS,3),'unifiedV1:neural:ConditionTrialMismatch');
end

function testRequiredMetadata(testCase)
TS = makeTS(1:3,[1 1 2],2,1:3);
broken = TS; broken.Header.Index = rmfield(broken.Header.Index,'iBLKTrial');
verifyError(testCase,@() buildNeuralTrialIndex(broken,3),'unifiedV1:neural:MissingProvenance');
broken = TS; broken.Trial = rmfield(broken.Trial,'Outcome');
verifyError(testCase,@() buildNeuralTrialIndex(broken,3),'unifiedV1:neural:MissingTrialMetadata');
TS.Header.Conditions.StimCon = [0 10 20];
verifyError(testCase,@() buildNeuralTrialIndex(TS,3),'unifiedV1:neural:InvalidConditionMetadata');
end

function testDistinctAndEmptyConditions(testCase)
TS = makeTS(1:4,[1 1 1 2],3,1:4);
TS.Header.Conditions.StimCon = [10 10 0];
idx = buildNeuralTrialIndex(TS,4);
data = repmat(reshape([-1 2 8 10],1,1,[]),2,3,1);
avg = averageNeuralConditions(data,idx);
verifyEqual(testCase,avg.TrialCount,[3;1;0]);
verifyEqual(testCase,avg.Maps(:,:,1),3*ones(2,3));
verifyEqual(testCase,avg.Maps(:,:,2),10*ones(2,3));
verifyTrue(testCase,all(isnan(avg.Maps(:,:,3)),'all'));
verifyEmpty(testCase,avg.DataTrialSlices{3});
verifyEmpty(testCase,avg.TSTrials{3});
verifyEqual(testCase,avg.ConditionMetadata.StimCon,[10;10;0]);
verifyEqual(testCase,avg.ConditionMetadata,idx.Properties.UserData.ConditionMetadata);
end

function testSavedListOrderAndMetadata(testCase)
TS = makeTS([2 4 6],[1 2 1],2,1:3);
TS.Header.Index.iValidBLKCond{1} = [3 1];
TS.Header.Index.iValidBLKTrialCond{1} = [6;2];
TS.Header.Conditions.GaborOrt = [0 90];
TS.Header.Conditions.StimCon = [0 16];
TS.Header.Conditions.ProjImg = {'O045-original.bmp','O135-original.bmp'};
idx = buildNeuralTrialIndex(TS,3);
avg = averageNeuralConditions(reshape(1:18,2,3,3),idx);
verifyEqual(testCase,avg.DataTrialSlices{1},[3;1]);
verifyEqual(testCase,avg.TSTrials{1},[6;2]);
verifyEqual(testCase,idx.GaborOrt,[0;90;0]);
verifyEqual(testCase,idx.StimCon,[0;16;0]);
verifyEqual(testCase,idx.ProjImg,["O045-original.bmp";"O135-original.bmp";"O045-original.bmp"]);
verifyEqual(testCase,avg.Maps(:,:,1),reshape(7:12,2,3));
end

function testNaNsPropagateWithoutPadding(testCase)
TS = makeTS(1:2,[1 1],1,1:2);
data = cat(3,[NaN -2;4 6],[2 4;8 10]);
avg = averageNeuralConditions(data,buildNeuralTrialIndex(TS,2));
verifyTrue(testCase,isnan(avg.Maps(1,1)));
verifyEqual(testCase,avg.Maps(1,2),1);
verifyEqual(testCase,avg.Maps(2,:),[6 8]);
end

function testSourceAndIndexGuards(testCase)
TS = makeTS(1:3,[1 1 2],2,1:3);
idx = buildNeuralTrialIndex(TS,3);
verifyError(testCase,@() averageNeuralConditions(zeros(2,2,2),idx),'unifiedV1:neural:SliceCountMismatch');
verifyError(testCase,@() averageNeuralConditions(1i*ones(2,2,3),idx),'unifiedV1:neural:InvalidDataTrial');
idx.ValidConditionPosition(1) = 2;
verifyError(testCase,@() averageNeuralConditions(ones(2,2,3),idx),'unifiedV1:neural:InvalidTrialIndex');
end

function testIndexedMatFileSource(testCase)
TS = makeTS([2 4 6 8],[1 1 2 2],2,[1 3 4]);
idx = buildNeuralTrialIndex(TS,4);
DataTrial = single(reshape(1:24,2,3,4)); %#ok<NASGU>
filename = [tempname '.mat'];
cleanup = onCleanup(@() delete(filename)); %#ok<NASGU>
save(filename,'DataTrial','-v7.3');
expected = averageNeuralConditions(DataTrial,idx);
fromPath = averageNeuralConditions(filename,idx);
source = matfile(filename,'Writable',true);
fromObject = averageNeuralConditions(source,idx);
verifyEqual(testCase,fromPath.Maps,expected.Maps);
verifyEqual(testCase,fromObject.Maps,expected.Maps);
verifyEqual(testCase,fromPath.TrialCount,expected.TrialCount);
verifyEqual(testCase,fromPath.DataTrialSlices,expected.DataTrialSlices);
verifyEqual(testCase,fromPath.TSTrials,expected.TSTrials);
verifyEqual(testCase,fromPath.Source,string(filename));
end

function testLegacyMatFileDoesNotSilentlyLoad(testCase)
TS = makeTS(1:2,[1 1],1,1:2);
idx = buildNeuralTrialIndex(TS,2);
DataTrial = ones(2,2,2); %#ok<NASGU>
filename = [tempname '.mat'];
cleanup = onCleanup(@() delete(filename)); %#ok<NASGU>
save(filename,'DataTrial','-v7');
verifyError(testCase,@() averageNeuralConditions(filename,idx),'unifiedV1:neural:PartialReadUnavailable');
end

function TS = makeTS(physical,conditions,nConditions,validSlices,outcomes)
if nargin<5, outcomes = 10*ones(size(physical)); end
TS.Trial = repmat(struct('CurrCond',1,'Outcome',0,'FlagOIBLK',0),max(physical),1);
for k = 1:numel(physical)
    TS.Trial(physical(k)) = struct('CurrCond',conditions(k),'Outcome',outcomes(k),'FlagOIBLK',1);
end
TS.Header.Index.iBLKTrial = physical(:)';
TS.Header.Index.iValidBLKCond = cell(1,nConditions);
TS.Header.Index.iValidBLKTrialCond = cell(1,nConditions);
for c = 1:nConditions
    slices = validSlices(conditions(validSlices)==c);
    TS.Header.Index.iValidBLKCond{c} = slices(:)';
    TS.Header.Index.iValidBLKTrialCond{c} = reshape(physical(slices),[],1);
end
TS.Header.Conditions.TypeCond = 3*ones(1,nConditions);
TS.Header.Conditions.GaborOrt = zeros(1,nConditions);
TS.Header.Conditions.StimCon = zeros(1,nConditions);
TS.Header.Conditions.ProjImg = repmat({''},1,nConditions);
end
