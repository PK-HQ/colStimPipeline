function w = buildFeatureDecoder(visualResponses)
% Input is visual-only training responses; no behavior or opto input accepted.
w = visualResponses{2}-visualResponses{1};
scale = (sum(w(:).*visualResponses{2}(:))-sum(w(:).*visualResponses{1}(:)))/2;
assert(isfinite(scale) && scale>0,'Invalid feature visual calibration.');
w = w/scale;
end
