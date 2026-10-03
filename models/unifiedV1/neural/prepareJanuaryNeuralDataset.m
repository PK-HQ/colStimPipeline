function dataset = prepareJanuaryNeuralDataset(source)
%PREPAREJANUARYNEURALDATASET Preserve the validated January observation.
% Input: observation struct or MAT containing observation. No animal reload,
% interpolation, condition merging, filtering, or filename-derived labels.
sourcePath='';
if ischar(source) || (isstring(source) && isscalar(source))
    sourcePath=char(source); loaded=load(sourcePath,'observation');
    source=loaded.observation;
end
assert(isstruct(source) && isscalar(source) && strcmp(source.RunID,'20240126R4'), ...
    'unifiedV1:neural:WrongJanuaryRun','Expected validated 20240126R4 observation.');
avg=source.Behavior;
assert(isequal(size(avg.Maps),[512 512 22]) && ...
    isequal(size(source.SessionMask),[512 512]) && ...
    isequal(size(source.SessionReferenceMap),[512 512]), ...
    'unifiedV1:neural:JanuaryShape','Expected 22 native 512x512 maps/reference.');
conditions=avg.ConditionMetadata;
assert(height(conditions)==22 && isequal(double(conditions.SavedConditionIndex),(1:22)'), ...
    'unifiedV1:neural:JanuaryConditions','Keep every exact saved condition in order.');
assert(all(ismember({'GaborOrt','StimCon','ProjImg'},conditions.Properties.VariableNames)), ...
    'unifiedV1:neural:MissingStimulusMetadata','Saved visual orientation/contrast/pattern metadata required.');
p=source.DiagnosticProjection;
assert(isequal(p.SavedConditionIndex,conditions.SavedConditionIndex), ...
    'unifiedV1:neural:ProjectionIdentity','Projection condition identity differs.');
conditions.TrialCount=avg.TrialCount;
conditions.DataTrialSlices=avg.DataTrialSlices;
conditions.TSTrials=avg.TSTrials;
for c=1:22
    assert(conditions.TrialCount(c)==numel(conditions.DataTrialSlices{c}) && ...
        conditions.TrialCount(c)==numel(conditions.TSTrials{c}), ...
        'unifiedV1:neural:DatasetProvenance','Contributing vectors must match counts.');
end
conditions.UnnormalizedProjection=p.Unnormalized;
conditions.NormalizedProjection=p.Normalized;
conditions.PatternedInput=repmat("unresolved",22,1);
conditions.BaselineIdentity=repmat("unresolved",22,1);
conditions.TargetOrientation=nan(22,1);
conditions.TargetIdentity=repmat("unresolved",22,1);
conditions.LabelEvidence=repmat("No explicit population-target linkage in saved condition metadata",22,1);
saved=source.SavedConditions;
if isfield(saved,'ProjImgGain')
    gain=double(saved.ProjImgGain(:)); assert(numel(gain)==22);
    conditions.ProjectorGain=gain;
    off=isfinite(gain) & gain==0;
    active=isfinite(gain) & gain>0 & strlength(conditions.ProjImg)>0;
    conditions.PatternedInput(off)="off";
    conditions.PatternedInput(active)="active-pattern";
    conditions.LabelEvidence(off)="Saved ProjImgGain=0; no patterned model opto drive";
end
% Only an explicitly named saved population-target field can resolve T0/T90.
% The actual January saved product has no such field. Never decode filenames.
if isfield(saved,'OptoTargetOrientation')
    target=double(saved.OptoTargetOrientation(:)); assert(numel(target)==22);
    known=ismember(target,[0 90]) & conditions.PatternedInput=="active-pattern";
    conditions.TargetOrientation(known)=target(known);
    conditions.TargetIdentity(known & target==0)="T0";
    conditions.TargetIdentity(known & target==90)="T90";
    conditions.LabelEvidence(known)="Explicit saved OptoTargetOrientation";
end
conditions.VisualRepresentable=ismember(double(conditions.GaborOrt),[0 90]) & ...
    isfinite(double(conditions.StimCon)) & conditions.StimCon>=0 & conditions.StimCon<=100;
conditions.VisualSF=nan(22,1); conditions.VisualPhase=nan(22,1);
for item={'GaborSF','GaborPhase'}
    name=item{1};
    if isfield(saved,name)
        values=saved.(name); values=double(values(:)); assert(numel(values)==22);
        if strcmp(name,'GaborSF'), conditions.VisualSF=values;
        else, conditions.VisualPhase=values; end
    end
end
% A zero-contrast input is zero regardless of SF/phase. Otherwise the current
% canonical encoder supports 2 cpd, phase 0 only.
conditions.VisualRepresentable=conditions.VisualRepresentable & ...
    (conditions.StimCon==0 | (conditions.VisualSF==2 & conditions.VisualPhase==0));
conditions.FullyRepresentable=conditions.VisualRepresentable & ...
    (conditions.PatternedInput=="off" | isfinite(conditions.TargetOrientation));
dataset=struct('RunID',source.RunID,'Conditions',conditions,'Maps',avg.Maps, ...
    'Mask',source.SessionMask,'ReferenceMap',source.SessionReferenceMap, ...
    'Reference',source.Reference,'Registration',source.Registration, ...
    'TrialIndex',source.TrialIndex,'SavedConditions',saved,'SourceObservation',sourcePath, ...
    'Sources',source.Sources,'ProjectionDefinition', ...
    'sum(M(mask).*W(mask))/sum(abs(W(mask))); full native maps retained', ...
    'SpatialMapping','No calibrated model-grid to imaging-pixel registration');
end
