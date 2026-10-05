function result=runJanuaryArchitectureFeasibility(outputDir,gridCount)
%RUNJANUARYARCHITECTUREFEASIBILITY Same frozen architecture/domain, no fitting.
% No empirical magnitudes are used to construct, classify or select the grid.
neural=fileparts(mfilename('fullpath')); repo=fileparts(fileparts(fileparts(neural)));
oldPath=path; cleanup=onCleanup(@() path(oldPath)); addpath(neural,fileparts(neural));
if nargin<1, outputDir=fullfile(repo,'outputs','unifiedV1Phase','architecture-feasibility'); end
if nargin<2, gridCount=101; end
referenceFile=fullfile(repo,'outputs','unifiedV1Phase','frozen-upstream-pooled-c0','januaryFrozenUpstream.mat');
loaded=load(referenceFile,'result'); reference=loaded.result; clear loaded
loaded=load(reference.FitFile,'result'); accepted=loaded.result; clear loaded
bounds=accepted.Fit.Bounds;
assert(isequal(bounds(1,:),[0 0]) && bounds(2,2)==10);
assert(isequal(accepted.FrozenFullParameters,reference.FrozenFullParameters));
assert(bounds(2,1)==reference.FrozenFullParameters(8));
sourceSHA=struct('Frozen',sha256(referenceFile),'Fit',sha256(reference.FitFile));
donor=reference.FrozenDonor;
base=buildPhaseV1Encoder();
basis=makeUpstreamContrastBasis(base,donor.FComplex,donor.Parameters);
% Validate the NEW factorization against unchanged accepted runtime results.
overlay=reference.Combined(:,{'Model','gOpto1','etaNorm'});
errors=zeros(4,2);
for m=1:4
    g=overlay.gOpto1(m); eta=overlay.etaNorm(m);
    f=upstreamContrastFactors(basis,g*eta);
    net=-g*f.NetA-g*eta*f.NetB;
    signed=-g*f.SignedA-g*eta*f.SignedB;
    expected=reference.ModelEffects(strcmp(reference.ModelEffects.Model,overlay.Model(m)),:);
    assert(height(expected)==4);
    errors(m,1)=max(abs(net-expected.NetModulation.'));
    errors(m,2)=max(abs(signed-expected.TargetAlignedSignedModulation.'));
end
assert(max(errors(:))<1e-12,'Feasibility factorization must reproduce accepted frozen states.');
if ~exist(outputDir,'dir'), mkdir(outputDir); end
save(fullfile(outputDir,'januaryFeasibilityBasis.mat'),'basis','-v7');
fprintf('Feasibility bounds g=[%.17g %.17g], eta=[%.17g %.17g]. No fit.\n',bounds(:,1),bounds(:,2));
sweep=sweepUpstreamFeasibility(basis,bounds,gridCount);
slope=reference.Observable.CalibrationSlopeSignedOnly; assert(slope>0);
labels=["V0/T0";"V0/T90";"V90/T0";"V90/T90"];
conditionSummary=table(labels,sum(sweep.NetModulation<0,1).', ...
    sweep.SignedPositiveConditionCounts.',sweep.SignedPositiveConditionCounts.'/sweep.TotalGridPoints, ...
    min(sweep.SignedModulationRaw,[],1).',max(sweep.SignedModulationRaw,[],1).', ...
    sweep.Certificate.ConditionNonpositiveOverDomain.',sweep.Certificate.MinimumLowerBound.', ...
    'VariableNames',{'Condition','NetNegativeCount','SignedPositiveCount','SignedPositiveFraction', ...
    'MinimumSignedRaw','MaximumSignedRaw','SignedNonpositiveDomainCertificate','CertificateMinimumBracket'});
ranges=table('Size',[0 12], ...
    'VariableTypes',{'string','double','double','double','double','double','double','double','double','double','double','double'}, ...
    'VariableNames',{'Criterion','Count','GainMinimum','GainMaximum','EtaMinimum','EtaMaximum', ...
    'N0NearestNormalizedDistance','N0NearestGridGain','N0NearestGridEta', ...
    'N3NearestNormalizedDistance','N3NearestGridGain','N3NearestGridEta'});
names=["All4 net-/signed+";"Combined mean net-/signed+"];
masks={sweep.BothAll4,sweep.CombinedBoth};
for k=1:2
    mask=masks{k};
    if ~any(mask), continue; end
    g=sweep.GainGrid(mask); eta=sweep.EtaGrid(mask);
    row=table(names(k),nnz(mask),min(g),max(g),min(eta),max(eta), ...
        'VariableNames',{'Criterion','Count','GainMinimum','GainMaximum','EtaMinimum','EtaMaximum'});
    for m=[1 4]
        distance=sqrt(((g-overlay.gOpto1(m))/bounds(2,1)).^2+((eta-overlay.etaNorm(m))/bounds(2,2)).^2);
        [closest,index]=min(distance); state=char(overlay.Model(m));
        row.([state 'NearestNormalizedDistance'])=closest;
        row.([state 'NearestGridGain'])=g(index);
        row.([state 'NearestGridEta'])=eta(index);
    end
    ranges=[ranges;row]; %#ok<AGROW>
end
certificate=sweep.Certificate;
certTable=array2table([certificate.HIntervals certificate.SignedBracketLowerBound ...
    certificate.CombinedSignedBracketLowerBound], ...
    'VariableNames',{'ProductMinimum','ProductMaximum','V0T0BracketLower','V0T90BracketLower', ...
    'V90T0BracketLower','V90T90BracketLower','CombinedBracketLower'});
points=array2table([sweep.GainGrid(:) sweep.EtaGrid(:) sweep.NetModulation ...
    sweep.SignedModulationRaw slope*sweep.SignedModulationRaw ...
    sweep.CombinedNet sweep.CombinedSignedRaw slope*sweep.CombinedSignedRaw ...
    double(sweep.NetNegativeAll4) double(sweep.SignedPositiveAll4) ...
    double(sweep.BothAll4) double(sweep.CombinedBoth)], ...
    'VariableNames',{'gOpto1','etaNorm','NetV0T0','NetV0T90','NetV90T0','NetV90T90', ...
    'SignedRawV0T0','SignedRawV0T90','SignedRawV90T0','SignedRawV90T90', ...
    'SignedCalibratedV0T0','SignedCalibratedV0T90','SignedCalibratedV90T0','SignedCalibratedV90T90', ...
    'CombinedNet','CombinedSignedRaw','CombinedSignedCalibrated', ...
    'NetNegativeAll4','SignedPositiveAll4','BothAll4','CombinedBoth'});
result=struct('Sweep',sweep,'Overlay',overlay,'ConditionSummary',conditionSummary, ...
    'FeasibleRanges',ranges,'CertificateTable',certTable,'SourceFrozenFile',referenceFile, ...
    'SourceFitFile',reference.FitFile,'SourceSHA256',sourceSHA, ...
    'FrozenStateReproductionMaxError',errors,'FComplex',donor.FComplex, ...
    'VisualGain',donor.Parameters.visualGain,'SignedCalibrationSlopeOnly',slope, ...
    'NetDefinition',reference.Observable.NetDefinition, ...
    'Guardrail','Net uncalibrated model activity: sign/relative contrast dependence only. No empirical magnitude selection, fit, decoder change or architectural expansion.');
writetable(sweep.Summary,fullfile(outputDir,'januaryFeasibilityCounts.csv'));
writetable(conditionSummary,fullfile(outputDir,'januaryFeasibilityConditions.csv'));
writetable(points,fullfile(outputDir,'januaryFeasibilityGrid.csv'));
writetable(certTable,fullfile(outputDir,'januaryFeasibilityCertificate.csv'));
writetable(ranges,fullfile(outputDir,'januaryFeasibilityRanges.csv'));
% Persist all numerical results/review BEFORE graphics. A figure repair can
% load this MAT and call plotJanuaryArchitectureFeasibility without resweeping.
result.FigureFiles=struct();
save(fullfile(outputDir,'januaryArchitectureFeasibility.mat'),'result','-v7');
writeJanuaryFeasibilityReview(result,outputDir);
result.FigureFiles=plotJanuaryArchitectureFeasibility(result,outputDir);
save(fullfile(outputDir,'januaryArchitectureFeasibility.mat'),'result','-v7');
disp(sweep.Summary); disp(conditionSummary); if ~isempty(ranges), disp(ranges); end
fprintf('FEASIBILITY_COMPLETE: %d grid points; %d unique products; max frozen reproduction error %.17g.\n', ...
    sweep.TotalGridPoints,sweep.UniqueProducts,max(errors(:)));
end
function value=sha256(file)
fid=fopen(file,'rb'); assert(fid>=0); cleanup=onCleanup(@() fclose(fid));
bytes=fread(fid,Inf,'*uint8');
digest=java.security.MessageDigest.getInstance('SHA-256'); digest.update(bytes);
value=lower(reshape(dec2hex(typecast(digest.digest(),'uint8'),2).',1,[]));
end
