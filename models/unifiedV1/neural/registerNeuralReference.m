function [W,mask,registration] = registerNeuralReference(referenceMap,referenceMask,referenceToSession,sessionSize)
%REGISTERNEURALREFERENCE Apply an existing reference -> session transform.
% No estimation or inversion. Continuous signed values use linear imwarp;
% the binary ROI uses nearest-neighbor. Output pixels match native DataTrial.
if ~isnumeric(referenceMap) || ~isreal(referenceMap) || ~ismatrix(referenceMap) || ...
        isempty(referenceMap) || issparse(referenceMap)
    error('unifiedV1:neural:InvalidReference','Reference must be a real full 2D numeric map.');
end
if ~islogical(referenceMask) || ~isequal(size(referenceMask),size(referenceMap))
    error('unifiedV1:neural:InvalidMask','Reference mask must be logical and match the map.');
end
if ~isa(referenceToSession,'affine2d') || ...
        any(~isfinite(referenceToSession.T(:))) || abs(det(referenceToSession.T))<eps
    error('unifiedV1:neural:InvalidTransform','Supply the existing nonsingular affine2d reference-to-session transform.');
end
if ~isnumeric(sessionSize) || ~isreal(sessionSize) || numel(sessionSize)~=2 || ...
        any(~isfinite(sessionSize(:)) | sessionSize(:)<1 | sessionSize(:)~=fix(sessionSize(:)))
    error('unifiedV1:neural:InvalidGrid','sessionSize must be [height width] in native pixels.');
end
if any(~isfinite(referenceMap(:)))
    error('unifiedV1:neural:InvalidReference','Reference map must be finite before interpolation.');
end
outputView = imref2d(double(sessionSize(:)'));
W = imwarp(double(referenceMap),referenceToSession,'linear', ...
    'OutputView',outputView,'FillValues',NaN);
warpedMask = imwarp(referenceMask,referenceToSession,'nearest', ...
    'OutputView',outputView,'FillValues',0);
mask = warpedMask & isfinite(W);
if ~any(mask(:))
    error('unifiedV1:neural:EmptyMask','No finite transformed ROI pixels overlap the session grid.');
end
registration = struct('Direction','reference-to-session','TransformMatrix', ...
    referenceToSession.T,'OutputSize',double(sessionSize(:)'), ...
    'MapInterpolation','linear','MaskInterpolation','nearest', ...
    'ExcludedNonfiniteWarpPixels',nnz(warpedMask & ~isfinite(W)));
end
