function base = buildPhaseV1Encoder()
% Parallel simple/complex classes, same RFs and spatial Gabor as reference.
p = buildUnifiedV1Params(); assert(p.PowerN==1,'Exact class pooling requires PowerN=1.');
rf = makeV1RFs(p); complexDrive = cell(1,2); simple = cell(1,2); linear = cell(1,2);
for v = 1:2
    [complexDrive{v},linear{v}] = computeV1Energy(p,rf,90*(v-1),100);
    q = linear{v};
    % RF phase phi means cos(carrier + phi): Rcos*cos(phi)-Rsin*sin(phi).
    simple{v} = cat(5,max(real(q),0),max(-imag(q),0),max(-real(q),0),max(imag(q),0));
end
% Match mean high-contrast response units before applying neuron fractions.
complexMean = (mean(complexDrive{1}(:))+mean(complexDrive{2}(:)))/2;
simpleMean = (mean(simple{1}(:))+mean(simple{2}(:)))/2;
assert(isfinite(complexMean) && complexMean>0 && isfinite(simpleMean) && simpleMean>0, ...
    'Canonical visual class means must be finite and positive.');
simpleScale = complexMean/simpleMean;
assert(isfinite(simpleScale) && simpleScale>0,'Invalid fixed simple/complex scaling.');
responseScaling = struct('referenceContrastPercent',100,'referenceSFcpd',p.stimulusSF, ...
    'referenceOrientations',[0 90],'referencePhaseDegrees',0,'complexScale',1, ...
    'simpleScale',simpleScale,'complexMeanBefore',complexMean,'simpleMeanBefore',simpleMean, ...
    'simpleMeanAfter',simpleScale*simpleMean, ...
    'convention','Equal arithmetic mean over the full spatial/SF/orientation grid and both canonical visual orientations; simple mean also averages all four phases. Fixed before population fractions and behavior fitting.');
poolC = cell(1,2); poolS = cell(1,2);
% Matched channel = 2 cpd, stimulus orientation, phase 0 for simple cells.
classNames = ["UnscaledSimple";"Complex";"ScaledSimple"];
diagnostics = table('Size',[6 5],'VariableTypes',{'double','string','double','double','double'}, ...
    'VariableNames',{'VisualOrientation','ResponseClass','MatchedPeak','MatchedIntegralMM2','WholePopulationMean'});
for v = 1:2
    taskSF = p.spatialFrequencies==p.stimulusSF; taskOri = p.orientations==90*(v-1);
    matchedSimple = simple{v}(:,:,taskSF,taskOri,1); matchedComplex = complexDrive{v}(:,:,taskSF,taskOri);
    peak = [max(matchedSimple,[],'all');max(matchedComplex,[],'all')];
    integral = [sum(matchedSimple,'all');sum(matchedComplex,'all')]*p.mmPerPixel^2;
    populationMean = [mean(simple{v}(:));mean(complexDrive{v}(:))];
    rows = (v-1)*3+(1:3);
    diagnostics.VisualOrientation(rows) = 90*(v-1); diagnostics.ResponseClass(rows) = classNames;
    diagnostics.MatchedPeak(rows) = [peak;peak(1)*simpleScale];
    diagnostics.MatchedIntegralMM2(rows) = [integral;integral(1)*simpleScale];
    diagnostics.WholePopulationMean(rows) = [populationMean;populationMean(1)*simpleScale];
    simple{v} = simple{v}*simpleScale;
    poolC{v} = computeNormalization(complexDrive{v},p);
    poolS{v} = computeNormalization(mean(simple{v},5),p);
end
responseScaling.canonicalDiagnostics = diagnostics;
responseScaling.diagnosticConvention = 'Before divisive normalization, population fractions or decoder weighting; matched phase-0 simple/complex 2-cpd channel; spatial integral=sum(response)*mmPerPixel^2; whole simple population mean averages all four phases.';
% Five equal-area radial strata, seven angular sites each, per orientation.
% Reflection offsets the two angular lattices by half a sector and preserves radii.
[angle,radius] = meshgrid(2*pi*(0:6)/7+pi/14,sqrt(((1:5)-.5)/5));
candidate0 = [2.5*radius(:).*cos(angle(:)),2*radius(:).*sin(angle(:))];
candidates = {candidate0,candidate0.*[1 -1]};
[~,order] = sort(sum(candidate0.^2,2),'ascend'); selected = order(1:20);
locations = {candidates{1}(selected,:),candidates{2}(selected,:)};
geometry = struct('candidateLocationsMM',{candidates},'columnLocationsMM',{locations}, ...
    'selectedCandidateIndices',selected,'ellipseDimensionsMM',[5 4], ...
    'candidateCountPerOrientation',35,'selectedCountPerOrientation',20, ...
    'construction','Five normalized ellipse radii sqrt((k-0.5)/5), seven angles 2*pi*j/7+pi/14; T90 reflects y; select the same 20 indices nearest the visual center in physical mm.');
axisMM = ((1:p.nPixels)-(p.nPixels+1)/2)*p.mmPerPixel;
[xx,yy] = meshgrid(axisMM); masks = cell(1,2);
unitMass = sum(exp(-(xx.^2+yy.^2)/(2*(p.singleColumnSigmaPixels*p.mmPerPixel)^2)),'all');
drive = cell(1,2); drivePool = drive;
for t = 1:2
    mask = zeros(size(xx));
    for j = 1:20
        mask = mask+exp(-((xx-locations{t}(j,1)).^2+(yy-locations{t}(j,2)).^2)/(2*(p.singleColumnSigmaPixels*p.mmPerPixel)^2));
    end
    mask((xx/2.5).^2+(yy/2).^2>1) = 0;
    mask = mask/sum(mask(:))*20*unitMass; masks{t} = mask;
    drive{t} = zeros(size(complexDrive{1}));
    index = find(p.orientations==90*(t-1));
    drive{t}(:,:,:,index) = repmat(p.G50*mask,1,1,numel(p.spatialFrequencies));
    drivePool{t} = computeNormalization(drive{t},p);
end
% A physical quadrature-phase test stimulus, not a synthetic channel rotation.
axisDeg = ((1:p.nPixels)-(p.nPixels+1)/2)/p.pixelsPerDegree;
[x,y] = meshgrid(axisDeg);
% One task-retinotopic readout envelope; never applied to drive or drivePool.
spatialEnvelope = exp(-(x.^2+y.^2)/(2*p.stimulusSigmaDegrees^2));
stim90 = spatialEnvelope.*cos(2*pi*p.stimulusSF*x+pi/2)/2;
f = find(p.spatialFrequencies==p.stimulusSF); o = find(p.orientations==0);
phase90 = unifiedV1Filter(stim90,rf{f,o});
base = struct('params',p,'complex',{complexDrive},'simple',{simple}, ...
    'linear',{linear},'poolC',{poolC},'poolS',{poolS},'drive',{drive},'drivePool',{drivePool}, ...
    'simpleScale',simpleScale,'responseScaling',responseScaling,'phases',[0 90 180 270], ...
    'columnLocationsMM',{locations},'columnGeometry',geometry, ...
    'optoMask',{masks},'phase90Test',phase90, ...
    'spatialEnvelope',spatialEnvelope, ...
    'spatialReadoutConvention','Common peak-one centered task-Gabor Gaussian: exp(-(xDeg^2+yDeg^2)/(2*stimulusSigmaDegrees^2)); fixed across primary readouts, classes, phases, fractions and clusters; decoder only');
end
