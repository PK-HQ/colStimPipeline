function result=runJanuaryFrozenUpstream(outputDir,fitFile,empiricalDir)
%RUNJANUARYFROZENUPSTREAM Frozen encoder diagnostic from accepted saved states.
% NO bootstrap, optimization, objective grid, calibration or decoder calls.
neural=fileparts(mfilename('fullpath')); root=fileparts(fileparts(fileparts(neural)));
oldPath=path; cleanup=onCleanup(@() path(oldPath)); addpath(neural,fileparts(neural));
if nargin<1
    outputDir=fullfile(root,'outputs','unifiedV1Phase','frozen-upstream-pooled-c0');
end
if nargin<2
    fitFile='C:/Users/pt8363/.codex/visualizations/2026/10/03/01a1039d-e74e-7133-9bfb-73c23559d970/january-neural-fit/januaryNeuralFit.mat';
end
if nargin<3
    empiricalDir=fullfile(root,'outputs','unifiedV1Phase','native-pooled-c0','january-pooled-c0');
end
loaded=load(fitFile,'result'); accepted=loaded.result; clear loaded
donor=accepted.FrozenContext.FrozenDonor;
assert(isequal(donor.FullFrozenParameters,accepted.FrozenFullParameters));
assert(isequal(accepted.Fit.Models(1).Parameters,[donor.Parameters.gOpto donor.Parameters.etaNorm]));
slope=accepted.FrozenContext.Slope; assert(isfinite(slope) && slope>0);
net=readtable(fullfile(empiricalDir,'januaryPooledContrastModulation.csv'));
net=net(strcmp(net.ROI,'SNR') & strcmp(net.Population,'Net'),:);
signed=readtable(fullfile(empiricalDir,'januaryPooledTargetAlignedSignedContrastModulation.csv'));
combined=readtable(fullfile(empiricalDir,'januaryPooledCombinedModulation.csv'));
combinedNet=combined(strcmp(combined.ROI,'SNR') & strcmp(combined.Population,'Net'),:);
combinedSigned=combined(strcmp(combined.ROI,'ExistingProjection') & ...
    strcmp(combined.Population,'TargetAlignedSignedProjection'),:);
assert(height(net)==4 && height(signed)==4 && height(combinedNet)==1 && height(combinedSigned)==1);
assert(isequal(net.VisualOrientation,[0;0;90;90]) && isequal(net.Target,{'T0';'T90';'T0';'T90'}));
assert(isequal(signed.VisualOrientation,net.VisualOrientation) && isequal(signed.Target,net.Target));
base=buildPhaseV1Encoder();
details=struct('PopulationDimensions',[base.params.nPixels base.params.nPixels ...
    numel(base.params.spatialFrequencies) numel(base.params.orientations)], ...
    'SpatialAxisDegrees',((1:base.params.nPixels)-(base.params.nPixels+1)/2)/base.params.pixelsPerDegree, ...
    'SpatialAxisMM',((1:base.params.nPixels)-(base.params.nPixels+1)/2)*base.params.mmPerPixel, ...
    'Orientations',base.params.orientations,'SpatialFrequencies',base.params.spatialFrequencies, ...
    'SimplePhases',base.phases,'FComplex',donor.FComplex, ...
    'SimpleScale',base.simpleScale,'ResponseScaling',base.responseScaling, ...
    'NetDefinition','mean(state.Population(:)); uniform full y/x/SF/orientation support; frozen complex fraction and equal four-phase simple mean.', ...
    'NetUnits','Uncalibrated model population activity; no empirical spatial mapping.', ...
    'SignedDefinition','Existing mean preferred90 minus preferred0; T0 multiplied by -1 and T90 by +1. Existing positive calibration slope reported separately.', ...
    'CalibrationSlopeSignedOnly',slope);
models=cell(4,1); modelTable=table(); comparison=table(); combinedTable=table();
predictionError=zeros(4,1); points=accepted.FrozenContext.PointIdentities;
for m=1:4
    par=donor.Parameters;
    par.gOpto=accepted.Fit.Models(m).Parameters(1);
    par.etaNorm=accepted.Fit.Models(m).Parameters(2);
    d=frozenUpstreamContrast(base,donor.FComplex,par); models{m}=d;
    rows=d.Summary; rows.Model=repmat(accepted.Fit.Models(m).Model,4,1);
    rows.gOpto1=repmat(par.gOpto,4,1); rows.etaNorm=repmat(par.etaNorm,4,1);
    rows.CalibratedTargetAlignedSignedModulation=slope*rows.TargetAlignedSignedModulation;
    modelTable=[modelTable;rows]; %#ok<AGROW>
    % Reproduce every accepted signed prediction, including duplicated C0 labels.
    predicted=zeros(8,1);
    for j=1:8
        target=90*strcmp(points.Target(j),"T90");
        k=find(rows.VisualOrientation==points.VisualOrientation(j) & rows.TargetOrientation==target);
        assert(isscalar(k));
        if points.Contrast(j)==0, raw=rows.SignedDeltaC0(k);
        else, assert(points.Contrast(j)==40); raw=rows.SignedDeltaC40(k); end
        predicted(j)=slope*raw;
    end
    predictionError(m)=max(abs(predicted-accepted.Fit.Models(m).Prediction));
    assert(predictionError(m)<1e-12,'Existing signed prediction reproduction failed.');
    empiricalNet=[net.Estimate;combinedNet.Estimate];
    empiricalSigned=[signed.Estimate;combinedSigned.Estimate];
    modelNet=[rows.NetModulation;d.CombinedNet];
    modelSigned=[rows.TargetAlignedSignedModulation;d.CombinedTargetAlignedSigned];
    caseCode=repmat("D",5,1);
    caseCode(modelNet<0 & modelSigned>0)="A";
    caseCode(modelNet<0 & modelSigned<=0)="B";
    caseCode(modelNet>=0 & modelSigned>0)="C";
    labels=["V0/T0";"V0/T90";"V90/T0";"V90/T90";"Combined mean"];
    c=table(repmat(accepted.Fit.Models(m).Model,5,1),labels,empiricalNet,modelNet, ...
        empiricalSigned,modelSigned,slope*modelSigned,sign(empiricalNet),sign(modelNet), ...
        sign(empiricalSigned),sign(modelSigned),caseCode, ...
        'VariableNames',{'Model','Condition','EmpiricalNet','ModelNet','EmpiricalAlignedSigned', ...
        'ModelAlignedSignedRaw','ModelAlignedSignedCalibrated','EmpiricalNetSign', ...
        'ModelNetSign','EmpiricalSignedSign','ModelSignedSign','Case'});
    comparison=[comparison;c]; %#ok<AGROW>
    combinedTable=[combinedTable;table(accepted.Fit.Models(m).Model,par.gOpto,par.etaNorm, ...
        d.CombinedNet,d.CombinedTargetAlignedSigned,slope*d.CombinedTargetAlignedSigned,caseCode(5), ...
        'VariableNames',{'Model','gOpto1','etaNorm','MeanNetModulation', ...
        'MeanAlignedSignedRaw','MeanAlignedSignedCalibrated','Case'})]; %#ok<AGROW>
end
result=struct('Models',{models},'ModelEffects',modelTable,'Comparison',comparison, ...
    'Combined',combinedTable,'Observable',details,'FrozenDonor',donor, ...
    'FitFile',fitFile,'EmpiricalDirectory',empiricalDir, ...
    'EmpiricalNet',net,'EmpiricalSigned',signed,'EmpiricalCombinedNet',combinedNet, ...
    'EmpiricalCombinedSigned',combinedSigned,'SignedReproductionMaxError',predictionError, ...
    'FrozenFullParameters',accepted.FrozenFullParameters, ...
    'Limit','Qualitative comparison of different neural readouts/supports. No net-response calibration, empirical/model spatial mapping, fitting or architectural inference from signed modulation alone.');
if ~exist(outputDir,'dir'), mkdir(outputDir); end
save(fullfile(outputDir,'januaryFrozenUpstream.mat'),'result','-v7');
writetable(modelTable,fullfile(outputDir,'januaryFrozenUpstreamEffects.csv'));
writetable(comparison,fullfile(outputDir,'januaryFrozenUpstreamComparison.csv'));
writetable(combinedTable,fullfile(outputDir,'januaryFrozenUpstreamCombined.csv'));
disp(combinedTable);
fprintf('Existing signed prediction reproduction max error %.17g.\n',max(predictionError));
end
