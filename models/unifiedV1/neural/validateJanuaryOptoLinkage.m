function result = validateJanuaryOptoLinkage(outputDir)
%VALIDATEJANUARYOPTOLINKAGE One bounded milestone; no fit or standalone MATLAB.
neural=fileparts(mfilename('fullpath')); repo=fileparts(fileparts(fileparts(neural)));
oldPath=path; restore=onCleanup(@() path(oldPath)); addpath(neural);
if ~exist(outputDir,'dir'), mkdir(outputDir); end
transcript=evalc('tests=runtests(fullfile(neural,''tests'',''testJanuaryOptoLinkage.m''));');
disp(transcript);
fid=fopen(fullfile(outputDir,'linkageValidation.txt'),'w'); assert(fid>=0);
cleanup=onCleanup(@() fclose(fid));
fprintf(fid,'MATLAB: %s\nTests: %d/%d passed\n%s',version,nnz([tests.Passed]),numel(tests),transcript);
clear cleanup
assert(all([tests.Passed]),'unifiedV1:neural:LinkageTests','New linkage tests must pass.');
root='\\172.17.49.6\data\Chip\Chip20240126';
r4=load(fullfile(root,'run4','M28D20240126R4TS.mat'),'TS');
r2path=fullfile(root,'run2','M28D20240126R2TS.mat');
r2=load(r2path,'TS');
s4=r4.TS.Header.Conditions; s2=r2.TS.Header.Conditions;
% Verify exact audited source copies and black baseline raster, not gain alone.
for name={'O00000HE0016G075S00100C74.bmp','O09000HE0016G080S00100C64.bmp'}
    [a,ma]=imread(fullfile(repo,'ColSeries','20240126',name{1}));
    [b,mb]=imread(fullfile(root,'run4',name{1}));
    assert(isequal(a,b) && isequal(ma,mb) && any(a(:)>0), ...
        'unifiedV1:neural:PatternCopy','Exact dated pattern and run4 clone must agree.');
end
[black,palette]=imread(fullfile(repo,'LumSeries','Dot0125P00000L000HTInf.bmp'));
assert(all(black(:)==0) && (isempty(palette) || all(palette(1,:)==0)), ...
    'unifiedV1:neural:BaselinePattern','Baseline bitmap must emit zero light.');
assert(all(strcmp(s2.ProjImg(2:end),'PK\LumSeries\Dot0125P00000L000HTInf.bmp')), ...
    'unifiedV1:neural:BaselinePattern','Unexpected R2 projector input.');
target=nan(22,1); label=strings(22,1); evidence=label;
for c=1:22
    [target(c),label(c),evidence(c)]=parseJanuaryPatternIdentity(s4.ProjImg{c},double(s4.ProjImgGain(c)));
end
assert(~any(label=="UNRESOLVED"),'unifiedV1:neural:UnknownJanuaryTarget','Every active condition must resolve.');
counts=cellfun(@numel,r4.TS.Header.Index.iValidBLKCond(:));
patterns=table((1:22)',double(s4.GaborOrt(:)),double(s4.StimCon(:)), ...
    string(s4.ProjImg(:)),label~="NONE",target,label,evidence,counts, ...
    'VariableNames',{'R4Condition','VisualOrientation','Contrast','ProjImg', ...
    'OptoActive','TargetOrientation','Target','Evidence','ValidTrialCount'});
matches=matchJanuaryVisualConditions(s2,s4);
matches.Target=label; matches.VisualOrientation=double(s4.GaborOrt(:));
matches.Contrast=double(s4.StimCon(:));
dataPath=fullfile(root,'run2','M28D20240126R2StabIntgS004E010.mat');
data=load(dataPath,'DataTrial');
observationPath='C:/Users/pt8363/.codex/visualizations/2026/10/02/01a0ff05-f273-7de3-8f87-0564f8116101/january-qc/neuralObservation20240126R4.mat';
loaded=load(observationPath,'observation'); observation=loaded.observation;
baseline=extractJanuaryBaseline(data.DataTrial,r2.TS,dataPath, ...
    observation.ReferenceMap,observation.ReferenceMask); clear data loaded
assert(isequal(observation.Behavior.TrialCount,counts), ...
    'unifiedV1:neural:R4Counts','Observation and saved R4 counts must agree.');
use=find(isfinite(matches.R2Condition) & label~="NONE");
empirical=matches(use,:);
empirical.BaselineTrialCount=baseline.Behavior.TrialCount(empirical.R2Condition);
empirical.OptoTrialCount=counts(use);
empirical.EmpiricalBaseline=baseline.NormalizedProjection(empirical.R2Condition);
empirical.EmpiricalOpto=observation.DiagnosticProjection.Normalized(use);
empirical.EmpiricalDelta=empirical.EmpiricalOpto-empirical.EmpiricalBaseline;
empirical.Interpretation=repmat("Cross-run difference; stable measurement assumption required",height(empirical),1);
baseline.TSSource=r2path;
baselineTable=baseline.Behavior.ConditionMetadata;
baselineTable.TrialCount=baseline.Behavior.TrialCount;
baselineTable.NormalizedProjection=baseline.NormalizedProjection;
baselineTable.OptoActive=false(height(baselineTable),1);
baselineTable.HasR4VisualMatch=ismember((1:11)',matches.R2Condition);
result=struct('Patterns',patterns,'Matches',matches,'Baseline',baseline, ...
    'BaselineConditions',baselineTable,'R4Observation',observation, ...
    'EmpiricalMatchedDifferences',empirical,'ReadyForNeuralFit',false, ...
    'Status','Linkage and empirical matched differences extracted; calibrated model-to-widefield measurement unresolved');
writetable(patterns,fullfile(outputDir,'januaryR4PatternLinkage.csv'));
writetable(matches,fullfile(outputDir,'januaryR2R4ExactMatches.csv'));
writetable(baselineTable,fullfile(outputDir,'januaryR2Conditions.csv'));
writetable(empirical,fullfile(outputDir,'januaryEmpiricalMatchedDifferences.csv'));
save(fullfile(outputDir,'januaryOptoLinkage.mat'),'result','-v7.3');
disp(patterns); disp(matches);
fprintf('Native R2 maps retained. No interpolation, model fitting, or uncalibrated amplitude residuals.\n');
fprintf('Linkage outputs: %s\n',outputDir);
end
