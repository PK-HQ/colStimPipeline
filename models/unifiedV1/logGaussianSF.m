function w = logGaussianSF(fTest,fPreferred,sigmaOctaves)
% Clean replacement: unit peak Gaussian in octave distance, not legacy code.
validateattributes(fTest,{'numeric'},{'real','finite','positive'});
validateattributes(fPreferred,{'numeric'},{'real','finite','positive'});
validateattributes(sigmaOctaves,{'numeric'},{'scalar','real','finite','positive'});
w = exp(-0.5*(log2(fTest./fPreferred)./sigmaOctaves).^2);
end
