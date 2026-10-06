function result=runCommonReferenceDecoderComparison(outputDir)
% One common saved donor, all42 actual behavior, exactly three existing families.
folder=fileparts(mfilename('fullpath')); model=fileparts(folder); repo=fileparts(fileparts(model));
oldPath=path; restore=onCleanup(@() path(oldPath)); addpath(folder,model);
if nargin<1, outputDir=fullfile(repo,'outputs','unifiedV1Phase','common-reference-decoder-comparison','fit'); end
if ~exist(outputDir,'dir'), mkdir(outputDir); end
assert(~exist(fullfile(outputDir,'decoderComparison.mat'),'file'), ...
    'unifiedV1:decoder:OutputExists','Preserve prior result; choose a new output directory.');
dataset=fullfile(repo,'outputs','unifiedV1Phase','common-reference-decoder-comparison','dataset');
manifest=jsondecode(fileread(fullfile(dataset,'behaviorDatasetProvenance.json')));
assert(strcmp(manifest.Status,'PASS actual completed choice/count reconstruction') && ...
    manifest.Blocks==42 && isequal(manifest.ClusterBlockCounts(:)',[9 17 16]));
file=fullfile(dataset,'behaviorObservations.csv');
assert(strcmp(commonDecoderHash(file),manifest.ObservationSHA256));
t=readtable(file); members=readtable(fullfile(dataset,'behaviorMemberships.csv'));
blocks=readtable(fullfile(dataset,'behaviorBlocks.csv'));
assert(strcmp(commonDecoderHash(fullfile(dataset,'behaviorMemberships.csv')),manifest.MembershipSHA256) && ...
    strcmp(commonDecoderHash(fullfile(dataset,'behaviorBlocks.csv')),manifest.BlockSHA256));
assert(height(blocks)==42 && numel(unique(string(blocks.Session)))==42 && ...
    numel(unique(string(t.ObservationID)))==height(t) && ...
    sum(t.TrialCount)==manifest.Trials && all(strcmp(blocks.Chamber,'L')));
for c=1:3, assert(nnz(blocks.PowerCluster==c)==manifest.ClusterBlockCounts(c)); end
state=loadCommonReferenceUpstream(); before=state.UpstreamStateSHA256;
base=buildPhaseV1Encoder(); families={'Columnar','FeatureSF','FeatureSFPhase'};
fits=cell(1,3); metrics=table(); predictions=table(); component=table();
for m=1:3
    cache=buildPhaseV1Cache(base,state.FComplex,families{m});
    assert(cache.primaryTensorNestingChecked && abs(cache.totalMass-1)<1e-12);
    dv=commonDecoderForwardRows(cache,t,state);
    fit=fitCommonDecoderNoise(dv,t.CorrectCount,t.TrialCount,t.PowerCluster,cache.canonicalVisualDV,[.01 100]);
    fit.Decoder=families{m}; fit.FrozenUpstream=state;
    assert(strcmp(fit.FrozenUpstream.UpstreamStateSHA256,before) && ...
        isequal(fit.FrozenUpstream.FullFrozenParameters,state.FullFrozenParameters));
    fit.PCorrect=min(max(.5*erfc(-dv./reshape(fit.sigmaRaw(t.PowerCluster),[],1)/sqrt(2)),1e-10),1-1e-10);
    fit.PCorrect=fit.PCorrect(:); fit.SignedDV=dv;
    % Keep the canonical signed task link; this is the existing orientation-PC.
    fit.Choice90Probability=fit.PCorrect;
    v0=t.NominalVisualOrientation==0; fit.Choice90Probability(v0)=1-fit.PCorrect(v0);
    fit.ObservationNLL=-t.CorrectCount.*log(fit.PCorrect)-(t.TrialCount-t.CorrectCount).*log1p(-fit.PCorrect);
    assert(abs(sum(fit.ObservationNLL)-fit.NLL)<1e-7*max(1,fit.NLL));
    fit.canonicalVisualDV=cache.canonicalVisualDV;
    fits{m}=fit;
    n=sum(t.TrialCount); k=fit.FreeParameterCount;
    metrics=[metrics;table(string(families{m}),fit.NLL,k,0,2*fit.NLL+2*k, ...
        2*fit.NLL+k*log(n),n,height(t), ...
        sqrt(sum(t.TrialCount.*(fit.PCorrect-t.CorrectCount./t.TrialCount).^2)/n), ...
        fit.sigmaRel(1),fit.sigmaRel(2),fit.sigmaRel(3),fit.BoundHits(1),fit.BoundHits(2),fit.BoundHits(3), ...
        'VariableNames',{'Decoder','NLL','DecoderParameterCount','UpstreamFreeParameterCount', ...
        'AIC','BIC','Trials','Conditions','CountWeightedRMSE','sigmaRel1','sigmaRel2','sigmaRel3','NoiseBoundHit1','NoiseBoundHit2','NoiseBoundHit3'})]; %#ok<AGROW>
    pred=t; pred.Decoder=repmat(string(families{m}),height(t),1);
    pred.PredictedCorrectPercent=100*fit.PCorrect; pred.PredictedChoice90Percent=100*fit.Choice90Probability;
    pred.ResidualCorrectPP=pred.PredictedCorrectPercent-t.MeasuredCorrectPercent;
    pred.ObservationNLL=fit.ObservationNLL;
    pred.FrozenUpstreamSHA256=repmat(string(before),height(t),1);
    predictions=[predictions;pred]; %#ok<AGROW>
    for c=0:3
        use=true(height(t),1); if c>0, use=t.PowerCluster==c; end
        for condition=["all","baseline","congruent","incongruent"]
            rows=use;
            if condition=="baseline", rows=rows & string(t.Pattern)=="baseline";
            elseif condition~="all"
                opto=string(t.Pattern)~="baseline"; o=zeros(height(t),1);
                o(string(t.Pattern)=="O90")=90;
                match=o==t.NominalVisualOrientation;
                if condition=="incongruent", match=~match; end
                rows=rows & opto & match;
            end
            if ~any(rows), continue; end
            nt=sum(t.TrialCount(rows));
            component=[component;table(string(families{m}),c,condition,sum(fit.ObservationNLL(rows)), ...
                nt,nnz(rows),sqrt(sum(t.TrialCount(rows).*(fit.PCorrect(rows)-t.CorrectCount(rows)./t.TrialCount(rows)).^2)/nt), ...
                'VariableNames',{'Decoder','PowerCluster','Condition','NLL','Trials','Observations','CountWeightedRMSE'})]; %#ok<AGROW>
        end
    end
    writetable(fit.Profiles,fullfile(outputDir,[families{m} '-noiseProfiles.csv']));
end
assert(all(cellfun(@(f) strcmp(f.FrozenUpstream.UpstreamStateSHA256,before),fits)));
[status,commit]=system(sprintf('git -C "%s" rev-parse HEAD',repo)); assert(status==0);
result=struct('FrozenUpstream',state,'Fits',{fits},'Metrics',metrics,'ComponentMetrics',component, ...
    'Predictions',predictions,'ObservationData',t,'Memberships',members,'Blocks',blocks, ...
    'DatasetProvenance',manifest,'GitCommit',strtrim(commit),'DatasetSHA256',manifest.ObservationSHA256, ...
    'Likelihood','Actual measured completed-response binomial NLL; omit combinatorial constant; clip[1e-10,1-1e-10].', ...
    'InformationCriteria','AIC=2*NLL+2*3; BIC=2*NLL+3*log(actual trials). Conditional independent-trial model with the saved Reference held fixed. Upstream was historically estimated on overlapping selected20 behavior; these are conditional nominal criteria, not unconditional or held-out evidence. Inspect noise bounds/profiles for regularity.', ...
    'CV','Unavailable: existing PhaseV1 infrastructure has no held-out/CV decoder path; no in-sample scores presented as held-out.', ...
    'SharedBaseline','Exact source observations contribute once; shared multi-power baseline owned by prespecified primary Cluster2. All block memberships retained for descriptive panels.', ...
    'GeometryLimit','Existing centered canonical SF2/phase0 stimulus and fixed20-column model used unchanged; exact observed geometry/columns retained as metadata. All42 include geometry variability; no latent corrections.', ...
    'Decision','Pending review of full-data/per-power residuals and dose ordering; no winner from parameter count alone.', ...
    'UpstreamFrozen','YES - provisionally; a decoder-independent reproducible failure is required to reopen.', ...
    'RunType','Same saved Reference donor/full42 actual behavior; no upstream fit or neural measurement mapping.');
files=dir(fullfile(folder,'*.m')); codeFiles=cell(numel(files)+4,1); codeHashes=codeFiles;
for j=1:numel(files),codeFiles{j}=fullfile(folder,files(j).name);end
core={'buildPhaseV1Cache.m','predictPhaseV1.m','buildPhaseV1Encoder.m','buildUnifiedV1Params.m'};
for j=1:4,codeFiles{numel(files)+j}=fullfile(model,core{j});end
for j=1:numel(codeFiles),codeHashes{j}=commonDecoderHash(codeFiles{j});end
result.CodeSHA256=table(string(codeFiles),string(codeHashes),'VariableNames',{'Path','SHA256'});
writetable(result.CodeSHA256,fullfile(outputDir,'sourceCodeHashes.csv'));
result=reportCommonDecoderEffects(result,outputDir,base);
writetable(metrics,fullfile(outputDir,'modelComparison.csv'));
writetable(component,fullfile(outputDir,'componentMetrics.csv'));
writetable(predictions,fullfile(outputDir,'conditionPredictions.csv'));
result.Status='Numerical fits complete; figure/runtime milestone pending.';
save(fullfile(outputDir,'decoderComparison.mat'),'result','-v7.3');
result.Figures=plotCommonReferenceDecoders(result,outputDir,base);
result.Status='Runtime comparison complete; scientific review required for adequacy/preference.';
save(fullfile(outputDir,'decoderComparison.mat'),'result','-v7.3');
fid=fopen(fullfile(outputDir,'comparisonReport.txt'),'w'); assert(fid>=0); closeFile=onCleanup(@() fclose(fid));
fprintf(fid,'Common saved Reference comparison; MATLAB %s; commit %s\n',version,result.GitCommit);
fprintf(fid,'Source %s\nsource SHA256 %s\nupstream SHA256 %s\n',state.SourceFile,state.SourceSHA256,before);
fprintf(fid,'%s\n%s\n%s\n%s\n',state.SelectionReason,state.PowerConvention,result.CV,result.GeometryLimit);
fprintf(fid,'%s\n%s\n',result.SharedBaseline,result.InformationCriteria);
for m=1:3
    fprintf(fid,'%s NLL=%.17g k=3 AIC=%.17g BIC=%.17g sigmaRel=[%.17g %.17g %.17g]\n', ...
        families{m},metrics.NLL(m),metrics.AIC(m),metrics.BIC(m),fits{m}.sigmaRel);
end
fprintf(fid,'Dose ordering tested in doseOrdering.csv; magnitude and ordering are separate.\nNo signed midpoint shift, CV score or upstream refit is claimed. Review residuals before deciding adequacy.\n');
disp(metrics);disp(result.DoseOrdering);
end
