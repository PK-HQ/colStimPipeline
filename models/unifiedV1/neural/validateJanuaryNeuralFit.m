function result=validateJanuaryNeuralFit(outputDir)
%VALIDATEJANUARYNEURALFIT One new-code milestone; accepted suites not repeated.
neural=fileparts(mfilename('fullpath')); oldPath=path;
restore=onCleanup(@() path(oldPath)); addpath(neural,fileparts(neural));
if ~exist(outputDir,'dir'), mkdir(outputDir); end
transcript=evalc('tests=runtests(fullfile(neural,''tests'',''testJanuaryNeuralFit.m''));');
disp(transcript);
fid=fopen(fullfile(outputDir,'neuralFitValidation.txt'),'w'); assert(fid>=0);
cleanup=onCleanup(@() fclose(fid));
fprintf(fid,'MATLAB %s\nNew tests %d/%d passed\n%s',version,nnz([tests.Passed]),numel(tests),transcript);
clear cleanup
assert(all([tests.Passed]),'unifiedV1:neural:FitTests','New neural fit tests must pass.');
% Save even a failed runtime transcript; bootstrap checkpoint is independent.
diary(fullfile(outputDir,'neuralFitRuntime.txt')); stopDiary=onCleanup(@() diary('off'));
result=runJanuaryNeuralFit(outputDir);
clear stopDiary
end
