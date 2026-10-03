function report = validateJanuaryNeuralObservation(outputDir)
%VALIDATEJANUARYNEURALOBSERVATION Run isolated tests, then actual January QC.
% Intended for the existing interactive MATLAB; source MAT files are read-only.
if ~exist(outputDir,'dir'), mkdir(outputDir); end
originalPath=path;
restorePath=onCleanup(@() path(originalPath)); %#ok<NASGU>
neuralDir=fileparts(mfilename('fullpath'));
addpath(neuralDir);
transcript=evalc('results=runtests(fullfile(neuralDir,''tests''));');
disp(transcript);
report=struct('MATLABVersion',version,'TestCount',numel(results), ...
    'Passed',nnz([results.Passed]),'Failed',nnz([results.Failed]), ...
    'Incomplete',nnz([results.Incomplete]));
filename=fullfile(outputDir,'validationReport.txt');
fid=fopen(filename,'w');
if fid<0, error('unifiedV1:neural:InvalidOutput','Cannot write validation report.'); end
closeFile=onCleanup(@() fclose(fid));
fprintf(fid,'MATLAB: %s\nSynthetic tests: %d/%d passed, %d failed, %d incomplete\n', ...
    report.MATLABVersion,report.Passed,report.TestCount,report.Failed,report.Incomplete);
fprintf(fid,'%s\n',transcript);
for k=1:numel(results)
    fprintf(fid,'%s: passed=%d failed=%d incomplete=%d\n', ...
        results(k).Name,results(k).Passed,results(k).Failed,results(k).Incomplete);
end
clear closeFile
assert(all([results.Passed]),'unifiedV1:neural:ValidationFailed', ...
    'Synthetic tests must all pass before January QC. Inspect results and validationReport.txt.');
[observation,files]=runJanuaryNeuralQC(outputDir);
report.Files=files;
report.MapSize=size(observation.Behavior.Maps);
report.PhysicalSlices=height(observation.TrialIndex);
report.ValidSlices=nnz(observation.TrialIndex.IsValid);
report.MaskPixels=nnz(observation.SessionMask);
report.WeightAbsoluteSum=observation.DiagnosticProjection.Properties.UserData.WeightAbsoluteSum;
fid=fopen(filename,'a');
closeFile=onCleanup(@() fclose(fid));
fprintf(fid,'Run: %s\nNative map size: %s\nPhysical/valid slices: %d/%d\nTransformed mask pixels: %d\nWeight absolute sum: %.17g\n', ...
    observation.RunID,mat2str(report.MapSize),report.PhysicalSlices, ...
    report.ValidSlices,report.MaskPixels,report.WeightAbsoluteSum);
fprintf(fid,'No baseline/opto or T0/T90 recoding; projections diagnostic only.\n');
clear closeFile
disp(report);
end
