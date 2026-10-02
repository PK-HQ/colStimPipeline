function idx = buildNeuralTrialIndex(TS,nDataTrial)
%BUILDNEURALTRIALINDEX Preserve saved DataTrial-to-TS provenance for one run.
% One table row represents one physical slice, including invalid slices.
% IsValid and ValidConditionIndex come only from the saved valid lists.
% ValidConditionPosition retains each list's order; invalid rows have NaN.
% SavedConditionIndex is the original trial's CurrCond. Raw optional stimulus
% fields are copied without recoding. Properties.UserData.ConditionMetadata
% includes every saved condition, including conditions with no valid slices.

requireFields(TS,{'Header','Trial'},'TS');
requireFields(TS.Header,{'Index'},'TS.Header');
requireFields(TS.Header.Index, ...
    {'iBLKTrial','iValidBLKCond','iValidBLKTrialCond'},'TS.Header.Index');
if ~isnumeric(nDataTrial) || ~isreal(nDataTrial) || ~isscalar(nDataTrial) || ...
        ~isfinite(nDataTrial) || nDataTrial<0 || nDataTrial~=fix(nDataTrial)
    error('unifiedV1:neural:InvalidSliceCount','nDataTrial must be a nonnegative integer scalar.');
end
nDataTrial = double(nDataTrial);
trialFields = {'CurrCond','Outcome','FlagOIBLK'};
if ~isstruct(TS.Trial) || ~all(isfield(TS.Trial,trialFields))
    error('unifiedV1:neural:MissingTrialMetadata', ...
        'TS.Trial must contain CurrCond, Outcome, and FlagOIBLK.');
end
saved = TS.Header.Index;
physical = indexVector(saved.iBLKTrial,'iBLKTrial', ...
    'unifiedV1:neural:InvalidPhysicalMap');
if numel(physical)~=nDataTrial
    error('unifiedV1:neural:SliceCountMismatch', ...
        'iBLKTrial has %d entries, but DataTrial has %d slices.',numel(physical),nDataTrial);
end
if any(physical<1 | physical>numel(TS.Trial))
    error('unifiedV1:neural:InvalidPhysicalMap','iBLKTrial contains an out-of-bounds TS trial.');
end
if numel(unique(physical))~=numel(physical)
    error('unifiedV1:neural:DuplicatePhysicalTrial','iBLKTrial contains duplicate TS trials.');
end
if any(diff(physical)<=0)
    error('unifiedV1:neural:NonChronologicalMap','iBLKTrial must be strictly increasing.');
end
if ~iscell(saved.iValidBLKCond) || ~isvector(saved.iValidBLKCond) || ...
        ~iscell(saved.iValidBLKTrialCond) || ~isvector(saved.iValidBLKTrialCond) || ...
        numel(saved.iValidBLKCond)~=numel(saved.iValidBLKTrialCond)
    error('unifiedV1:neural:InvalidConditionLists', ...
        'Saved slice and TS-trial condition lists must be nonempty cell vectors of equal length.');
end
nConditions = numel(saved.iValidBLKCond);
mappedTrials = TS.Trial(physical);
trialData = zeros(nDataTrial,numel(trialFields));
for f = 1:numel(trialFields)
    name = trialFields{f};
    values = {mappedTrials.(name)};
    good = cellfun(@(v) (isnumeric(v) || islogical(v)) && isreal(v) && ...
        isscalar(v) && isfinite(v),values);
    if ~all(good)
        error('unifiedV1:neural:InvalidTrialMetadata', ...
            'Mapped TS trial %d has nonscalar or nonfinite %s.',physical(find(~good,1)),name);
    end
    trialData(:,f) = cellfun(@double,values(:));
end
currCond = trialData(:,1);
if any(currCond~=fix(currCond) | currCond<1 | currCond>nConditions)
    error('unifiedV1:neural:InvalidTrialMetadata', ...
        'Mapped CurrCond values must index the saved condition lists.');
end

isValid = false(nDataTrial,1);
validConditionIndex = nan(nDataTrial,1);
validConditionPosition = nan(nDataTrial,1);
for c = 1:nConditions
    slices = indexVector(saved.iValidBLKCond{c},sprintf('iValidBLKCond{%d}',c), ...
        'unifiedV1:neural:InvalidValidSlice');
    original = indexVector(saved.iValidBLKTrialCond{c}, ...
        sprintf('iValidBLKTrialCond{%d}',c),'unifiedV1:neural:ConditionVectorMismatch');
    if any(slices<1 | slices>nDataTrial)
        error('unifiedV1:neural:InvalidValidSlice','Condition %d contains an out-of-bounds slice.',c);
    end
    if numel(unique(slices))~=numel(slices) || any(isValid(slices))
        error('unifiedV1:neural:DuplicateValidSlice', ...
            'Condition %d repeats a slice within or across valid condition lists.',c);
    end
    if ~isequal(physical(slices),original)
        error('unifiedV1:neural:ConditionVectorMismatch', ...
            'Condition %d: iBLKTrial(iValidBLKCond{c}) disagrees with iValidBLKTrialCond{c}.',c);
    end
    if any(currCond(slices)~=c)
        error('unifiedV1:neural:ConditionTrialMismatch', ...
            'Condition %d disagrees with the mapped original trials'' CurrCond.',c);
    end
    isValid(slices) = true;
    validConditionIndex(slices) = c;
    validConditionPosition(slices) = (1:numel(slices))';
end

idx = table((1:nDataTrial)',physical,currCond,trialData(:,2),trialData(:,3), ...
    isValid,validConditionIndex,validConditionPosition,currCond, ...
    'VariableNames',{'DataTrialSlice','TSTrial','CurrCond','Outcome','FlagOIBLK', ...
    'IsValid','ValidConditionIndex','ValidConditionPosition','SavedConditionIndex'});
conditionMetadata = table((1:nConditions)','VariableNames',{'SavedConditionIndex'});
% These are the saved Header.Conditions fields, not reconstructed identities.
if isfield(TS.Header,'Conditions')
    conditions = TS.Header.Conditions;
    if ~isstruct(conditions) || ~isscalar(conditions)
        error('unifiedV1:neural:InvalidConditionMetadata','TS.Header.Conditions must be a scalar struct.');
    end
    for field = {'TypeCond','GaborOrt','StimCon'}
        name = field{1};
        if isfield(conditions,name)
            values = conditions.(name);
            if ~isnumeric(values) || ~isreal(values) || ~isvector(values) || numel(values)~=nConditions
                error('unifiedV1:neural:InvalidConditionMetadata', ...
                    'Header.Conditions.%s must contain one numeric value per saved condition.',name);
            end
            conditionMetadata.(name) = values(:);
        end
    end
    if isfield(conditions,'ProjImg')
        values = conditions.ProjImg;
        isTextCell = iscell(values) && all(cellfun(@(v) ischar(v) && ...
            (isrow(v) || isempty(v)),values(:)));
        if ~(isstring(values) || isTextCell) || ~isvector(values) || numel(values)~=nConditions
            error('unifiedV1:neural:InvalidConditionMetadata', ...
                'Header.Conditions.ProjImg must contain one text value per saved condition.');
        end
        conditionMetadata.ProjImg = string(values(:));
    end
end
for f = 2:width(conditionMetadata)
    name = conditionMetadata.Properties.VariableNames{f};
    values = conditionMetadata.(name);
    idx.(name) = values(currCond,:);
end
idx.Properties.UserData = struct('ConditionMetadata',conditionMetadata);
end

function requireFields(value,names,location)
if ~isstruct(value) || ~isscalar(value) || ~all(isfield(value,names))
    error('unifiedV1:neural:MissingProvenance', ...
        '%s must be a scalar struct containing: %s.',location,strjoin(names,', '));
end
end

function values = indexVector(values,name,errorID)
if ~isnumeric(values) || ~isreal(values) || (~isvector(values) && ~isempty(values)) || ...
        any(~isfinite(values(:)) | values(:)~=fix(values(:)))
    error(errorID,'%s must be an integer-valued numeric vector.',name);
end
values = double(values(:));
end
