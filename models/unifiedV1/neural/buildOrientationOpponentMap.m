function [W,reference] = buildOrientationOpponentMap(responses,orientationLabels)
%BUILDORIENTATIONOPPONENTMAP Signed saved response90 - response0.
% Use historical RespCondPCA without recomputing PCA, filtering, or scaling.
if ~isnumeric(responses) || ~isreal(responses) || issparse(responses) || ...
        isempty(responses) || ndims(responses)>3
    error('unifiedV1:neural:InvalidOrientationResponses','Responses must be a real H-by-W-by-orientation numeric array.');
end
if ~isnumeric(orientationLabels) || ~isreal(orientationLabels) || ...
        ~isvector(orientationLabels) || numel(orientationLabels)~=size(responses,3) || ...
        any(~isfinite(orientationLabels(:)))
    error('unifiedV1:neural:InvalidOrientationLabels','Provide one finite saved degree label per response plane.');
end
zero = find(orientationLabels==0);
ninety = find(orientationLabels==90);
if isempty(zero) || isempty(ninety)
    error('unifiedV1:neural:MissingOrientation','Saved labels must include 0 and 90 degrees.');
end
if numel(zero)~=1 || numel(ninety)~=1
    error('unifiedV1:neural:AmbiguousOrientation','0 and 90 degree labels must each occur exactly once.');
end
W = double(responses(:,:,ninety))-double(responses(:,:,zero));
reference = struct('OrientationLabels',orientationLabels(:), ...
    'ZeroIndex',zero,'NinetyIndex',ninety,'SignConvention','response90-response0', ...
    'PositiveMeaning','stronger 90-degree response','Representation','saved RespCondPCA');
end
