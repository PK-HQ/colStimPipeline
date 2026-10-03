function [observation,files] = runJanuaryNeuralQC(outputDir)
%RUNJANUARYNEURALQC Read only the settled January products; save review QC.
% Requires Image Processing Toolbox. Explicitly loads the legacy DataTrial
% array (~440 MiB) rather than claiming indexed access to MAT v5 files.
% All source products remain read-only. outputDir is a caller-owned QC folder.
if ~(ischar(outputDir) && isrow(outputDir)) && ...
        ~(isstring(outputDir) && isscalar(outputDir) && ~ismissing(outputDir))
    error('unifiedV1:neural:InvalidOutput','Supply an output directory for QC artifacts.');
end
if strlength(string(outputDir))==0
    error('unifiedV1:neural:InvalidOutput','Supply a nonempty output directory.');
end
root='\\172.17.49.6\data\Chip\Chip20240126';
source=struct('Orientation',fullfile(root,'run0','M28D20240126R0OrientationP2.mat'), ...
    'Transform',fullfile(root,'transformParams.mat'), ...
    'TS',fullfile(root,'run4','M28D20240126R4TS.mat'), ...
    'DataTrial',fullfile(root,'run4','M28D20240126R4StabIntgS004E010.mat'), ...
    'ReferenceGreen',fullfile(root,'green_binned.bmp'), ...
    'SessionGreen',fullfile(root,'green3_binned.bmp'));
ori=load(source.Orientation,'RespCondPCA','Ort','Mask');
tform=load(source.Transform,'transformParams');
trial=load(source.TS,'TS');
referenceGreen=imread(source.ReferenceGreen);
sessionGreen=imread(source.SessionGreen);
if ~isequal([size(referenceGreen,1) size(referenceGreen,2)],size(ori.Mask))
    error('unifiedV1:neural:ReferenceGridMismatch','Reference green and orientation mask must share the grid.');
end
data=load(source.DataTrial,'DataTrial');
observation=buildJanuaryNeuralObservation(data.DataTrial,trial.TS, ...
    ori.RespCondPCA,ori.Ort,ori.Mask,tform.transformParams, ...
    [size(sessionGreen,1) size(sessionGreen,2)]);
clear data
observation.Sources=source;
observation.Behavior.Source=string(source.DataTrial);
observation.SavedConditions=trial.TS.Header.Conditions;
observation.QC=struct('NativeMapUnits','saved dF/F', ...
    'ReferenceUnits','saved RespCondPCA response90-response0', ...
    'RunRestriction','January 20240126R4 only', ...
    'UnresolvedClassification','No baseline/opto or T0/T90 classification inferred');
if ~exist(outputDir,'dir'), mkdir(outputDir); end
files=writeJanuaryNeuralQC(observation,referenceGreen,sessionGreen,outputDir);
files.Observation=fullfile(outputDir,'neuralObservation20240126R4.mat');
save(files.Observation,'observation','-v7.3');
end
