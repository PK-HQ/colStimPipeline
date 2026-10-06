function result=validateCommonReferenceDecoderComparison(outputDir)
% Single interactive milestone: new tests, all42 fit and diagnostic figures.
folder=fileparts(mfilename('fullpath'));model=fileparts(folder);repo=fileparts(fileparts(model));
oldPath=path;restore=onCleanup(@() path(oldPath));addpath(folder,model);
if nargin<1,outputDir=fullfile(repo,'outputs','unifiedV1Phase','common-reference-decoder-comparison','fit');end
if ~exist(outputDir,'dir'),mkdir(outputDir);end
assert(~exist(fullfile(outputDir,'decoderComparison.mat'),'file'),'Do not overwrite a completed comparison.');
diary(fullfile(outputDir,'runtime.txt'));stopDiary=onCleanup(@() diary('off'));
transcript=evalc('tests=runtests(fullfile(folder,''tests'',''testCommonReferenceDecoders.m''));');disp(transcript);
fid=fopen(fullfile(outputDir,'validation.txt'),'w');assert(fid>=0);closeFile=onCleanup(@() fclose(fid));
fprintf(fid,'MATLAB %s\nNew tests %d/%d passed\n%s',version,nnz([tests.Passed]),numel(tests),transcript);clear closeFile
assert(all([tests.Passed]),'unifiedV1:decoder:Tests','New common-reference decoder tests must pass.');
result=runCommonReferenceDecoderComparison(outputDir);
result.RuntimeValidation=struct('TestsPassed',nnz([tests.Passed]),'TestsTotal',numel(tests),'MATLABVersion',version);
save(fullfile(outputDir,'decoderComparison.mat'),'result','-v7.3');
end
