function result = runJanuaryNeuralForwardComparison(observationFile,checkpointFile,metadataFile,outputDir)
%RUNJANUARYNEURALFORWARDCOMPARISON Fixed parameters, exact upstream population.
% No fitting, source writes, behavioral rescoring, spatial registration, or
% inferred T0/T90 identities. Incomplete opto rows retain a marked visual-only
% counterfactual and NaN in their matched-model column.
neuralDir=fileparts(mfilename('fullpath')); modelDir=fileparts(neuralDir);
oldPath=path; restore=onCleanup(@() path(oldPath));
addpath(modelDir,neuralDir);
dataset=prepareJanuaryNeuralDataset(observationFile);
context=loadJanuaryPhaseV1Checkpoint(checkpointFile,metadataFile);
base=buildPhaseV1Encoder();
tableParts=cell(numel(context.Cases),1);
for k=1:numel(context.Cases)
    donor=context.Cases(k); t=dataset.Conditions;
    t.ParameterDonor=repmat(donor.Donor,height(t),1);
    t.FComplex=repmat(donor.FComplex,height(t),1);
    t.VisualGain=repmat(donor.Parameters.visualGain,height(t),1);
    t.gOptoFrozen=repmat(donor.Parameters.gOpto,height(t),1);
    t.etaNormFrozen=repmat(donor.Parameters.etaNorm,height(t),1);
    t.ModelObservable=nan(height(t),1);
    t.MatchedModelObservable=nan(height(t),1);
    t.VisualOnlyCounterfactual=nan(height(t),1);
    t.ComparisonScope=repmat("unsupported-visual-condition",height(t),1);
    t.SignAgreement=nan(height(t),1);
    for c=1:height(t)
        if ~t.VisualRepresentable(c), continue; end
        visualOnly=observePhaseV1Population(base,donor.FComplex,double(t.GaborOrt(c)), ...
            double(t.StimCon(c)),donor.Parameters,[]);
        t.VisualOnlyCounterfactual(c)=visualOnly;
        t.ModelObservable(c)=visualOnly;
        t.ComparisonScope(c)="visual-only-counterfactual; opto target unresolved";
        if t.FullyRepresentable(c)
            target=[];
            if t.PatternedInput(c)=="active-pattern", target=t.TargetOrientation(c); end
            matched=observePhaseV1Population(base,donor.FComplex,double(t.GaborOrt(c)), ...
                double(t.StimCon(c)),donor.Parameters,target);
            t.MatchedModelObservable(c)=matched; t.ModelObservable(c)=matched;
            t.ComparisonScope(c)="fully-represented";
        end
        if t.ModelObservable(c)~=0 && t.NormalizedProjection(c)~=0
            t.SignAgreement(c)=double(sign(t.ModelObservable(c))==sign(t.NormalizedProjection(c)));
        end
    end
    tableParts{k}=t;
end
comparison=vertcat(tableParts{:});
diagnostics=summarizeJanuaryForwardComparison(comparison);
bridge=struct('EntryPoint','buildPhaseV1Encoder -> observePhaseV1Population', ...
    'BehavioralEntryPoint','buildPhaseV1Cache -> predictPhaseV1', ...
    'Shape',[101 101 4 12],'SimplePhases',[0 90 180 270], ...
    'PixelsPerDegree',base.params.pixelsPerDegree,'MMPerPixel',base.params.mmPerPixel, ...
    'Observable','Uniform spatial/SF mean of preferred90 minus preferred0 of the exact post-normalization fraction/phase population marginal', ...
    'SpatialMapping','Canonical model geometry only; no calibrated 101x101 to 512x512 imaging map', ...
    'UnitLimitation','Model response and empirical dF/F projection have different units/readouts; no amplitude calibration or fitted weights', ...
    'OptoLimitation','Canonical model drive is not the experimental DMD bitmap reconstruction', ...
    'StateReused','base.complex/simple/poolC/poolS/drive/drivePool; identical upstream state feeding all primary behavioral readouts');
result=struct('Dataset',dataset,'CheckpointContext',context,'Comparison',comparison, ...
    'Diagnostics',diagnostics,'Bridge',bridge,'Status','forward complete; unresolved population-target linkage prevents neural fit', ...
    'ReadyForNeuralFit',false);
if ~exist(outputDir,'dir'), mkdir(outputDir); end
export=comparison;
export.DataTrialSlices=cellfun(@(v) mat2str(v(:)'),export.DataTrialSlices,'UniformOutput',false);
export.TSTrials=cellfun(@(v) mat2str(v(:)'),export.TSTrials,'UniformOutput',false);
writetable(export,fullfile(outputDir,'januaryNeuralModelComparison.csv'));
writetable(export(export.ParameterDonor==context.Cases(1).Donor,:), ...
    fullfile(outputDir,'januaryComparison22Conditions.csv'));
writetable(diagnostics,fullfile(outputDir,'januaryForwardDiagnostics.csv'));
result.Figures=plotJanuaryNeuralForwardComparison(comparison,context,outputDir);
save(fullfile(outputDir,'januaryNeuralForwardComparison.mat'),'result','-v7.3');
fid=fopen(fullfile(outputDir,'forwardReport.txt'),'w');
assert(fid>=0,'unifiedV1:neural:OutputReport','Cannot write forward report.');
closeFile=onCleanup(@() fclose(fid));
fprintf(fid,'Fixed January forward comparison\nMATLAB: %s\nCheckpoint: %s\nBlock: %d; cluster: %d\n', ...
    version,checkpointFile,context.BlockIndex,context.ClusterID);
fprintf(fid,'22 native 512x512 maps retained; %d valid slices. No parameters fitted.\n',sum(dataset.Conditions.TrialCount));
fprintf(fid,'Fully represented conditions: %d/22. Active-pattern target labels unresolved: %d.\n', ...
    nnz(dataset.Conditions.FullyRepresentable),nnz(dataset.Conditions.PatternedInput=="active-pattern" & ...
    ~isfinite(dataset.Conditions.TargetOrientation)));
fprintf(fid,'%s\n%s\n',bridge.Observable,bridge.UnitLimitation);
fprintf(fid,'No calibrated imaging registration. No opto-minus-baseline or T0/T90 deltas computed while identities unresolved.\n');
fprintf(fid,'Ready for first neural-constrained fit: NO. Need explicit pattern-to-population-target mapping and a justified neural observation/readout calibration.\n');
clear closeFile
disp(diagnostics); fprintf('January fixed forward outputs: %s\n',outputDir);
end
