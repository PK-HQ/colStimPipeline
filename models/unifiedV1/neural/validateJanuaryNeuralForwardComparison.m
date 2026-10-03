function result = validateJanuaryNeuralForwardComparison(outputDir)
%VALIDATEJANUARYNEURALFORWARDCOMPARISON One milestone command, no optimizers.
% Existing observation tests remain accepted; run only newly added bridge tests.
neural=fileparts(mfilename('fullpath')); repo=fileparts(fileparts(fileparts(neural)));
oldPath=path; restore=onCleanup(@() path(oldPath));
addpath(neural,fileparts(neural));
if ~exist(outputDir,'dir'), mkdir(outputDir); end
transcript=evalc('tests=runtests(fullfile(neural,''tests'',''testJanuaryForwardBridge.m''));');
disp(transcript); fid=fopen(fullfile(outputDir,'forwardValidation.txt'),'w');
assert(fid>=0); closeFile=onCleanup(@() fclose(fid));
fprintf(fid,'MATLAB: %s\nNew bridge tests: %d/%d passed\n%s\n',version,nnz([tests.Passed]),numel(tests),transcript);
clear closeFile
assert(all([tests.Passed]),'unifiedV1:neural:BridgeValidationFailed','New bridge tests must pass before real forward execution.');
observation='C:/Users/pt8363/.codex/visualizations/2026/10/02/01a0ff05-f273-7de3-8f87-0564f8116101/january-qc/neuralObservation20240126R4.mat';
checkpoint=fullfile(repo,'outputs','unifiedV1PhaseFinal','final-20261001_005304_882','final-results.mat');
metadata='\\172.17.49.6\data\Chip\Meta\summary\statisticsL-final43.mat';
result=runJanuaryNeuralForwardComparison(observation,checkpoint,metadata,outputDir);
end
