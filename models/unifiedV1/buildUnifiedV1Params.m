function p = buildUnifiedV1Params()
% Fixed encoder; tunable quantities live in the fitting result, not here.
p.nPixels = 101; p.pixelsPerDegree = 50;
p.orientations = 0:15:165; p.spatialFrequencies = [1 2 4 8];
p.bandwidthOctaves = 1.5; p.aspectRatio = 1.5;
p.sfPeak = 3.7076; p.sfDistributionSigmaOctaves = 1.1850;
p.sfPoolSigmaOctaves = 0.3; p.orientationPoolSigma = 20;
p.orientationPoolDC = 1; p.orientationPoolAmplitude = 2;
p.G50 = 1e-6; p.PowerN = 1;
p.stimulusSF = 2; p.stimulusSigmaDegrees = 2/6;
p.trainingContrast = 100; p.mmPerPixel = 0.08;
p.singleColumnSigmaPixels = 2.5;
p.defaultColumns = 20; p.defaultPower = 1;
p.gOptoBounds = [0 100]; p.etaNormBounds = [0 10];
p.sigmaBounds = [0.02 5];
p.featureDimensions = {'y','x','spatialFrequency','preferredOrientation'};
p.quadratureRepresentation = 'complex RF; squared-magnitude energy';
p.boundaryConvention = 'zero-padded linear convolution, same output size';
end
