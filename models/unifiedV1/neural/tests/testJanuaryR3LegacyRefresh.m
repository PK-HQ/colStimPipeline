function tests=testJanuaryR3LegacyRefresh
tests=functiontests(localfunctions);
end
function setupOnce(testCase)
neural=fileparts(fileparts(mfilename('fullpath'))); addpath(neural,fileparts(neural));
prior='C:/Users/pt8363/.codex/visualizations/2026/10/02/01a0ff05-f273-7de3-8f87-0564f8116101';
options=struct('CalibrationFile',fullfile(prior,'january-calibrated-opto','januaryCalibratedOpto.mat'), ...
    'LinkageFile',fullfile(prior,'january-linkage','januaryOptoLinkage.mat'), ...
    'Replicates',5000,'Seed',4172603,'GridCount',25);
loaded=load(options.CalibrationFile,'result'); c=loaded.result;
loaded=load(options.LinkageFile,'result'); l=loaded.result;
[r3c,r3l,p]=prepareJanuaryR3LegacyFit(c,l,options);
testCase.TestData=struct('OldCalibration',c,'OldLinkage',l,'R3Calibration',r3c, ...
    'R3Linkage',r3l,'Provenance',p,'Options',options);
end
function testPreservesPredictorAndReference(testCase)
d=testCase.TestData;
verifyEqual(testCase,d.R3Calibration.Calibration,d.OldCalibration.Calibration);
verifyEqual(testCase,d.R3Calibration.FrozenParameterSource,d.OldCalibration.FrozenParameterSource);
verifyEqual(testCase,d.R3Linkage.Baseline,d.OldLinkage.Baseline);
[oldEval,~]=makeJanuaryNeuralEvaluator(d.OldCalibration,d.OldLinkage);
[newEval,~]=makeJanuaryNeuralEvaluator(d.R3Calibration,d.R3Linkage);
for theta=[.05926234438084618 6.136021842679357;.0877547389967783 6.136021842679357;.0852156428344388 0]'
    verifyEqual(testCase,newEval(theta'),oldEval(theta'),'AbsTol',1e-12);
end
end
function testReplacesObservationsAndTrialIdentities(testCase)
d=testCase.TestData; l=d.R3Linkage; t=l.EmpiricalMatchedDifferences;
verifyEqual(testCase,t.OptoTrialCount,[10;10;10;9;10;10;10;10]);
verifyEqual(testCase,t.TargetRunID,repmat("20240126R3",8,1));
verifyEqual(testCase,t.OptoCondition,[3;4;11;12;13;14;21;22]);
verifyEqual(testCase,t.EmpiricalDelta,t.EmpiricalOpto-t.EmpiricalBaseline);
verifyNotEqual(testCase,t.EmpiricalDelta,d.OldLinkage.EmpiricalMatchedDifferences.EmpiricalDelta);
verifyEqual(testCase,d.R3Calibration.Comparison.EmpiricalDelta,t.EmpiricalDelta);
verifyTrue(testCase,contains(l.R4Observation.Behavior.Source,'run3'));
verifyEqual(testCase,height(l.R4Observation.TrialIndex),220);
verifyTrue(testCase,d.Provenance.ProvenanceChecksPassed);
end
function testRejectsCalibrationTransport(testCase)
d=testCase.TestData; bad=d.OldCalibration;
bad.FrozenParameterSource.Parameters.visualGain=.0284914350460654;
verifyError(testCase,@() prepareJanuaryR3LegacyFit(bad,d.OldLinkage,d.Options), ...
    'unifiedV1:neural:R3FrozenDonor');
end
function testRejectsChangedSeed(testCase)
d=testCase.TestData; options=d.Options; options.Seed=4172604;
verifyError(testCase,@() prepareJanuaryR3LegacyFit(d.OldCalibration,d.OldLinkage,options), ...
    'unifiedV1:neural:R3Conventions');
end
