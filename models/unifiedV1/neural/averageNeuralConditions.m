function avg = averageNeuralConditions(DataTrialSource,idx,varargin)
%AVERAGENEURALCONDITIONS Average saved valid slices in native coordinates.
% Source: real single/double H-by-W-by-N array, v7.3 MAT filename, or MatFile
% containing DataTrial. File sources are reopened read-only and read one slice
% at a time. Older MAT files require an explicitly loaded numeric array.
% Name/value context: RunID (text), BlockIndex (positive integer or []).
% Means use double accumulation and propagate NaNs. Empty conditions retain
% a NaN map, zero TrialCount, and empty DataTrialSlices/TSTrials.
% No blank subtraction, filtering, registration, contrast merging, or recoding.

p = inputParser;
addParameter(p,'RunID',"",@(v) (ischar(v) && (isrow(v) || isempty(v))) || ...
    (isstring(v) && isscalar(v) && ~ismissing(v)));
addParameter(p,'BlockIndex',[],@(v) isempty(v) || (isnumeric(v) && isreal(v) && ...
    isscalar(v) && isfinite(v) && v>=1 && v==fix(v)));
parse(p,varargin{:});
conditionMetadata = validateIndex(idx);
nConditions = height(conditionMetadata);
sourcePath = "";
if isnumeric(DataTrialSource)
    if ~(isa(DataTrialSource,'single') || isa(DataTrialSource,'double')) || ...
            ~isreal(DataTrialSource) || issparse(DataTrialSource) || ndims(DataTrialSource)>3
        error('unifiedV1:neural:InvalidDataTrial','DataTrial must be a real, full single/double array with at most three dimensions.');
    end
    imageSize = [size(DataTrialSource,1),size(DataTrialSource,2)];
    nDataTrial = size(DataTrialSource,3);
    fileBacked = false;
else
    if isa(DataTrialSource,'matlab.io.MatFile')
        sourcePath = string(DataTrialSource.Properties.Source);
    elseif (ischar(DataTrialSource) && isrow(DataTrialSource)) || ...
            (isstring(DataTrialSource) && isscalar(DataTrialSource) && ~ismissing(DataTrialSource))
        sourcePath = string(DataTrialSource);
    else
        error('unifiedV1:neural:InvalidDataTrial','Source must be a numeric array, MAT filename, or MatFile.');
    end
    fid = fopen(sourcePath,'r');
    if fid<0
        error('unifiedV1:neural:UnreadableSource','Cannot read MAT file: %s.',sourcePath);
    end
    closeFile = onCleanup(@() fclose(fid));
    header = fread(fid,128,'*char')';
    clear closeFile
    if ~startsWith(header,'MATLAB 7.3 MAT-file')
        error('unifiedV1:neural:PartialReadUnavailable', ...
            ['Indexed file reads require MAT v7.3. This file uses an older format; ' ...
             'pass an explicitly loaded DataTrial array if memory permits: %s.'],sourcePath);
    end
    info = whos('-file',char(sourcePath),'DataTrial');
    if isempty(info)
        error('unifiedV1:neural:MissingDataTrial','MAT file has no DataTrial variable.');
    end
    if ~ismember(info.class,{'single','double'}) || info.complex || info.sparse || numel(info.size)>3
        error('unifiedV1:neural:InvalidDataTrial','Saved DataTrial must be a real, full single/double array with at most three dimensions.');
    end
    data = matfile(char(sourcePath),'Writable',false);
    savedSize = info.size;
    savedSize(end+1:3) = 1;
    imageSize = savedSize(1:2);
    nDataTrial = savedSize(3);
    fileBacked = true;
end
if any(imageSize==0)
    error('unifiedV1:neural:InvalidDataTrial','DataTrial must have nonempty spatial dimensions.');
end
if nDataTrial~=height(idx)
    error('unifiedV1:neural:SliceCountMismatch', ...
        'DataTrial has %d slices, but the physical trial index has %d rows.',nDataTrial,height(idx));
end

avg = struct;
avg.RunID = string(p.Results.RunID);
avg.BlockIndex = p.Results.BlockIndex;
avg.Source = sourcePath;
avg.ConditionMetadata = conditionMetadata;
avg.ConditionIndex = conditionMetadata.SavedConditionIndex;
avg.Maps = nan(imageSize(1),imageSize(2),nConditions);
avg.TrialCount = zeros(nConditions,1);
avg.DataTrialSlices = cell(nConditions,1);
avg.TSTrials = cell(nConditions,1);
for c = 1:nConditions
    rows = find(idx.IsValid & idx.ValidConditionIndex==c);
    [~,order] = sort(idx.ValidConditionPosition(rows));
    rows = rows(order);
    slices = idx.DataTrialSlice(rows);
    avg.TrialCount(c) = numel(slices);
    avg.DataTrialSlices{c} = slices;
    avg.TSTrials{c} = idx.TSTrial(rows);
    if isempty(slices), continue; end
    total = zeros(imageSize);
    for k = 1:numel(slices)
        if fileBacked
            plane = data.DataTrial(:,:,slices(k));
        else
            plane = DataTrialSource(:,:,slices(k));
        end
        total = total + double(plane);
    end
    avg.Maps(:,:,c) = total/numel(slices);
end
end

function metadata = validateIndex(idx)
names = {'DataTrialSlice','TSTrial','CurrCond','Outcome','FlagOIBLK','IsValid', ...
    'ValidConditionIndex','ValidConditionPosition','SavedConditionIndex'};
if ~istable(idx) || ~all(ismember(names,idx.Properties.VariableNames))
    error('unifiedV1:neural:InvalidTrialIndex','idx must be a complete buildNeuralTrialIndex table.');
end
for f = [1:5,7:9]
    value = idx.(names{f});
    if ~isnumeric(value) || ~isreal(value) || ~isequal(size(value),[height(idx),1])
        error('unifiedV1:neural:InvalidTrialIndex','idx.%s must be a real numeric column.',names{f});
    end
end
if ~islogical(idx.IsValid) || ~isequal(size(idx.IsValid),[height(idx),1]) || ...
        ~isequal(idx.DataTrialSlice,(1:height(idx))') || ...
        any(~isfinite(idx.TSTrial) | idx.TSTrial<1 | idx.TSTrial~=fix(idx.TSTrial)) || ...
        any(diff(idx.TSTrial)<=0)
    error('unifiedV1:neural:InvalidTrialIndex','idx must retain the complete ordered physical slice map.');
end
context = idx.Properties.UserData;
if ~isstruct(context) || ~isscalar(context) || ~isfield(context,'ConditionMetadata') || ...
        ~istable(context.ConditionMetadata) || ...
        ~ismember('SavedConditionIndex',context.ConditionMetadata.Properties.VariableNames)
    error('unifiedV1:neural:InvalidTrialIndex','idx is missing its saved ConditionMetadata table.');
end
metadata = context.ConditionMetadata;
nConditions = height(metadata);
if nConditions<1 || ~isequal(metadata.SavedConditionIndex,(1:nConditions)') || ...
        any(~isfinite(idx.CurrCond) | idx.CurrCond~=fix(idx.CurrCond) | ...
        idx.CurrCond<1 | idx.CurrCond>nConditions) || ...
        ~isequal(idx.SavedConditionIndex,idx.CurrCond) || ...
        any(idx.ValidConditionIndex(idx.IsValid)~=idx.CurrCond(idx.IsValid)) || ...
        any(~isnan(idx.ValidConditionIndex(~idx.IsValid))) || ...
        any(~isnan(idx.ValidConditionPosition(~idx.IsValid)))
    error('unifiedV1:neural:InvalidTrialIndex','idx condition membership disagrees with the saved condition indices.');
end
for c = 1:nConditions
    positions = idx.ValidConditionPosition(idx.IsValid & idx.ValidConditionIndex==c);
    if ~isequal(sort(positions),(1:numel(positions))')
        error('unifiedV1:neural:InvalidTrialIndex','Condition %d has invalid saved-list positions.',c);
    end
end
end
