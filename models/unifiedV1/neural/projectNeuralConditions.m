function projection = projectNeuralConditions(maps,W,mask)
%PROJECTNEURALCONDITIONS Diagnostic signed projections, retaining pixel units.
% No z-scoring, fitted weights, map filtering, or omission of masked NaNs.
if ~isnumeric(maps) || ~isreal(maps) || isempty(maps) || ndims(maps)>3 || ...
        issparse(maps) || ~isnumeric(W) || ~isreal(W) || ~ismatrix(W) || ...
        ~isequal([size(maps,1) size(maps,2)],size(W))
    error('unifiedV1:neural:InvalidProjectionMaps','Maps and reference must share a nonempty 2D spatial grid.');
end
if ~islogical(mask) || ~isequal(size(mask),size(W)) || ~any(mask(:))
    error('unifiedV1:neural:InvalidMask','Projection mask must be logical, nonempty, and match the grid.');
end
weights = double(W(mask));
if any(~isfinite(weights))
    error('unifiedV1:neural:NonfiniteWeights','All masked reference weights must be finite.');
end
denominator = sum(abs(weights));
if denominator==0
    error('unifiedV1:neural:ZeroWeightMass','Normalized projection requires nonzero sum(abs(W(mask))).');
end
raw = nan(size(maps,3),1);
for c=1:size(maps,3)
    M = double(maps(:,:,c));
    raw(c) = sum(M(mask).*weights);
end
projection = table((1:size(maps,3))',raw,raw/denominator, ...
    'VariableNames',{'SavedConditionIndex','Unnormalized','Normalized'});
projection.Properties.UserData = struct('WeightAbsoluteSum',denominator, ...
    'PixelCount',nnz(mask),'DiagnosticOnly',true);
end
