function files=regenerateJanuaryNeuralFigures(outputDir)
%REGENERATEJANUARYNEURALFIGURES Plot-only recovery from a completed saved fit.
% Runs only the graphics regressions. Does not bootstrap, evaluate a model,
% optimize, alter calibration/bounds, or rewrite the saved numerical result.
neural=fileparts(mfilename('fullpath')); oldPath=path;
restore=onCleanup(@() path(oldPath)); addpath(neural);
savedFile=fullfile(outputDir,'januaryNeuralFit.mat');
assert(exist(savedFile,'file')==2,'unifiedV1:neural:MissingSavedFit', ...
    'Completed numerical fit not found: %s',savedFile);
loaded=load(savedFile,'result');
assert(isfield(loaded,'result') && all(isfield(loaded.result, ...
    {'Bootstrap','Fit','Metrics','ContrastRatios','Identifiability'})), ...
    'unifiedV1:neural:IncompleteSavedFit','Saved result lacks required plotting inputs.');
transcript=evalc('tests=runtests(fullfile(neural,''tests'',''testJanuaryNeuralPlots.m''));');
disp(transcript);
fid=fopen(fullfile(outputDir,'plotRegenerationValidation.txt'),'w'); assert(fid>=0);
closeReport=onCleanup(@() fclose(fid));
fprintf(fid,'MATLAB %s\nPlot-only tests %d/%d passed\n%s', ...
    version,nnz([tests.Passed]),numel(tests),transcript);
clear closeReport
assert(all([tests.Passed]),'unifiedV1:neural:PlotTests','Plot-only regression tests must pass.');
files=plotJanuaryNeuralFit(loaded.result,outputDir);
fprintf('Regenerated %d figures from the saved fit. Numerical MAT/CSV outputs unchanged.\n',numel(files));
end
