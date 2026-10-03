function observation = buildJanuaryNeuralObservation(DataTrialSource,TS,responses,orientationLabels,referenceMask,referenceToSession,sessionSize)
%BUILDJANUARYNEURALOBSERVATION January 20240126R4 native 2D observation.
% Caller supplies that run's data and existing January reference products.
% No baseline/opto or T0/T90 recoding; saved condition identities stay distinct.
% For legacy MAT files explicitly load DataTrial before calling this helper.
if isnumeric(DataTrialSource)
    nSlices = size(DataTrialSource,3);
else
    if isa(DataTrialSource,'matlab.io.MatFile')
        sourcePath = DataTrialSource.Properties.Source;
    else
        sourcePath = char(DataTrialSource);
    end
    info = whos('-file',sourcePath,'DataTrial');
    if isempty(info), error('unifiedV1:neural:MissingDataTrial','Source has no DataTrial.'); end
    dims = info.size; dims(end+1:3)=1; nSlices=dims(3);
end
idx = buildNeuralTrialIndex(TS,nSlices);
avg = averageNeuralConditions(DataTrialSource,idx,'RunID','20240126R4');
if ~isequal([size(avg.Maps,1) size(avg.Maps,2)],double(sessionSize(:)'))
    error('unifiedV1:neural:SessionGridMismatch','Session green and native DataTrial must share the spatial grid.');
end
[referenceMap,reference] = buildOrientationOpponentMap(responses,orientationLabels);
[W,mask,registration] = registerNeuralReference(referenceMap,referenceMask,referenceToSession,sessionSize);
projection = projectNeuralConditions(avg.Maps,W,mask);
observation = struct('RunID','20240126R4','ReferenceRunID','20240126R0', ...
    'TrialIndex',idx,'Behavior',avg,'ReferenceMap',referenceMap, ...
    'ReferenceMask',referenceMask,'SessionReferenceMap',W,'SessionMask',mask, ...
    'Reference',reference,'Registration',registration,'DiagnosticProjection',projection);
end
