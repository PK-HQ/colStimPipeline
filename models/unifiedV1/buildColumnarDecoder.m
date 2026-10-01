function w = buildColumnarDecoder(p,visualResponses)
% Every position and SF receives the same weight within an orientation.
w = repmat(reshape(-cosd(2*p.orientations),1,1,1,[]), ...
    p.nPixels,p.nPixels,numel(p.spatialFrequencies),1);
scale = (sum(w(:).*visualResponses{2}(:))-sum(w(:).*visualResponses{1}(:)))/2;
assert(isfinite(scale) && scale>0,'Invalid columnar visual calibration.');
w = w/scale;
end
