function result = runUnifiedV1PowerClusters(options)
% Three experimental power clusters; no individual-session fitting or Bill load.
if nargin==0, options = struct(); end
modelDir = fileparts(mfilename('fullpath')); root = fileparts(fileparts(modelDir));
dataRoot = unifiedV1DataRoot();
if isfield(options,'DataRoot'), dataRoot = options.DataRoot; end
cfg = struct('DataRoot',dataRoot, ...
    'ModelFile',fullfile(dataRoot,'Chip','Meta','summary','statisticsL-final43.mat'), ...
    'VisualGainBounds',[0.1 10],'NStarts',3,'BaselineEvaluations',200, ...
    'OptoEvaluations',400,'JointEvaluations',1000,'Tolerance',1e-5,'Seed',417, ...
    'BaselineChangeFactor',1.25,'DiagnosticNLLThreshold',10, ...
    'SaveFullPopulation',false,'MakePlots',true,'DensePoints',101);
fields = fieldnames(options);
for i = 1:numel(fields)
    assert(isfield(cfg,fields{i}),'Unknown pooled fitting option: %s',fields{i});
    cfg.(fields{i}) = options.(fields{i});
end
validateattributes(cfg.VisualGainBounds,{'numeric'},{'vector','numel',2,'positive','finite','increasing'});
assert(cfg.VisualGainBounds(1)<=1 && cfg.VisualGainBounds(2)>=1,'Gain bounds must include unity.');
for name = {'NStarts','BaselineEvaluations','OptoEvaluations','JointEvaluations','DensePoints'}
    validateattributes(cfg.(name{1}),{'numeric'},{'scalar','integer','positive'});
end
validateattributes(cfg.Tolerance,{'numeric'},{'scalar','positive','finite'});
validateattributes(cfg.BaselineChangeFactor,{'numeric'},{'scalar','>',1});
validateattributes(cfg.DiagnosticNLLThreshold,{'numeric'},{'scalar','positive'});
validateattributes(cfg.SaveFullPopulation,{'logical'},{'scalar'});
oldPath = path; cleanup = onCleanup(@() path(oldPath)); %#ok<NASGU>
addpath(root,modelDir);
testUnifiedV1Pooled();
[clusters,provenance] = loadUnifiedV1PowerClusters(cfg.ModelFile);
p = buildUnifiedV1Params();
outputDir = fullfile(root,'outputs','unifiedV1', ...
    ['Chip-L-pooled-' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);
assert(~isfolder(outputDir)); mkdir(outputDir);
result = struct('config',cfg,'provenance',provenance,'clusters',clusters, ...
    'params',p,'outputDir',outputDir,'status','building encoder');
fprintf('Pooled output: %s\n',outputDir);
encoder = buildUnifiedV1Encoder(p);
opto = struct('targetOrientation',90,'numColumns',p.defaultColumns, ...
    'power',p.defaultPower,'scaling','fixedPerColumn','mask',[]);
cache = makeUnifiedV1Cache(encoder,opto,1);
result.optoSpecification = opto;
result.physicalInputConvention = ['Same nominal 20-column unit-drive template in all clusters and hypotheses; ', ...
    'gOpto is effective drive. Delivered Ptotal is reported from saved experimental metadata.'];
result.decoderTraining = encoder.decoders.training;
result.memoryAudit = memoryAudit(encoder,cache,clusters);
result.tests = testUnifiedV1(encoder,opto,cache);
assert(all(arrayfun(@(c) isfinite(c.weibull.nativeRescoredNLL),clusters)));
result.status = 'native counts audited; encoder checks passed';
save(fullfile(outputDir,'prepared.mat'),'result','-v7.3');
fit = fitUnifiedV1PowerClusters(cache,clusters,p,cfg,provenance.orderedDeliveredPower, ...
    fullfile(outputDir,'fit-checkpoint.mat'));
% Persist completed fits before any table or figure packaging.
save(fullfile(outputDir,'completed-fit.mat'),'fit','-v7.3');
result.fit = fit;
[result.summary,result.fitSummary] = summarizeFits(fit,clusters);
result.scoreLabel = 'Merged nominal-count NLL';
result.benchmarkLabel = 'saved Weibull rescored on native Merged contrasts';
result.diagnosticCriterion = sprintf( ...
    'Flag baseline gain/noise ratios outside [1/%.3g, %.3g], or NLL improvement > %.3g; descriptive thresholds.', ...
    cfg.BaselineChangeFactor,cfg.BaselineChangeFactor,cfg.DiagnosticNLLThreshold);
result.interpretation = ['Primary result is constrained fit A; joint fit B is a numerical diagnostic. ', ...
    'Scores use historical reconstructed nominal counts, not measured raw trial totals. ', ...
    'Saved Weibull parameters were fitted to binned counts; native rescoring does not refit them. ', ...
    'Convergence and bound hits must be checked before treating estimates as maxima.'];
result.dense = repmat(struct('x',[],'data',[],'columnar',[],'feature',[], ...
    'weibull',[],'columnarDetails',[],'featureDetails',[]),3,1);
for c = 1:3
    x = linspace(0,max(100,max([clusters(c).data.xByCondition{:}])),cfg.DensePoints);
    grid = struct('xByCondition',{{x,x,x}},'y',nan(3,numel(x)), ...
        'valid',true(3,numel(x)));
    result.dense(c).x = x; result.dense(c).data = grid;
    labels = {'columnar','feature'};
    for d = 1:2
        parameters = fit.hypotheses(d).constrained.clusters(c).parameters;
        [prediction,details] = predictUnifiedV1Pooled(cache,grid,parameters);
        for condition = 1:3
            details.DV{condition} = details.DV{condition}(:,:,d);
            details.correctSignedDV{condition} = details.correctSignedDV{condition}(:,:,d);
        end
        result.dense(c).(labels{d}) = prediction(:,:,d);
        result.dense(c).([labels{d} 'Details']) = details;
    end
    names = {'baseline','con','incon'}; curves = zeros(3,numel(x));
    for condition = 1:3
        q = clusters(c).weibull.fit.(names{condition}).params;
        curves(condition,:) = 100*(q(2)+(1-exp(-(x/q(3)).^q(4)))*(1-q(1)-q(2)));
    end
    result.dense(c).weibull = curves;
end
if cfg.SaveFullPopulation, result.encoder = encoder; end
result.status = 'fits and numerical summaries complete';
save(fullfile(outputDir,'results.mat'),'result','-v7.3');
writetable(result.summary,fullfile(outputDir,'cluster-parameters.csv'));
writetable(result.fitSummary,fullfile(outputDir,'fit-comparison.csv'));
if cfg.MakePlots
    [result.figurePaths,result.structureMaps] = plotUnifiedV1PowerClusters(result,encoder,cache);
end
result.status = 'completed bounded pooled fits';
save(fullfile(outputDir,'results.mat'),'result','-v7.3');
disp(result.summary); disp(result.fitSummary);
fprintf('%s\n%s\n',result.scoreLabel,result.benchmarkLabel);
fprintf('Results: %s\n',outputDir);
end

function audit = memoryAudit(encoder,cache,clusters)
names = {'encoder'}; value = encoder; w = whos('value'); bytes = w.bytes;
fields = {'energy','pool','drive','drivePool','weights','mass'};
for i = 1:numel(fields)
    value = cache.(fields{i}); w = whos('value');
    names{end+1} = ['shared cache.' fields{i}]; bytes(end+1) = w.bytes; %#ok<AGROW>
end
allX = [];
for c = 1:3, allX = [allX clusters(c).data.xByCondition{:}]; end %#ok<AGROW>
audit = struct('requestedClusters',1:3,'selectedBlocks',[clusters.blockIdx], ...
    'basisStimuli',2,'uniqueNativeVisualStimuli',2*numel(unique(allX)), ...
    'sizes',table(string(names(:)),bytes(:)/2^20,'VariableNames',{'Cache','MiB'}), ...
    'totalMiB',sum(bytes)/2^20,'fullSpatialResolution',true,'deterministic',true, ...
    'baselineParameters',6,'constrainedOptoParameters',4,'jointParameters',10);
disp(audit.sizes);
fprintf(['Memory/computation audit: clusters [1 2 3]; selected blocks %s; ', ...
    '%d unique native visual stimuli, represented by 2 cached unit-contrast templates.\n'], ...
    mat2str(audit.selectedBlocks),audit.uniqueNativeVisualStimuli);
fprintf(['Total logical cache %.2f MiB; full spatial resolution; one shared opto cache.\n', ...
    'Per decoder: 6 baseline parameters, frozen before 4 opto parameters; joint diagnostic 10.\n', ...
    'Deterministic analytic Gaussian probabilities; no Monte Carlo or filtering inside optimization.\n'],audit.totalMiB);
end

function [rows,totals] = summarizeFits(fit,clusters)
row = struct('Decoder',"",'Fit',"",'PowerCluster',NaN,'PowerMedian_mW',NaN, ...
    'PowerMin_mW',NaN,'PowerMax_mW',NaN,'VisualGain',NaN,'Sigma',NaN, ...
    'gOpto',NaN,'etaNorm',NaN,'GainRatioToA',NaN,'SigmaRatioToA',NaN, ...
    'BaselineNLL',NaN,'CongruentNLL',NaN, ...
    'IncongruentNLL',NaN,'MergedNominalCountNLL',NaN,'WeibullNativeNLL',NaN, ...
    'WeibullLegacyBinnedNLL',NaN,'DeltaNLLvsWeibull',NaN,'GainBound',false, ...
    'SigmaBound',false,'gOptoBound',false,'etaNormBound',false,'Converged',false);
rows = repmat(row,12,1); index = 0;
total = struct('Decoder',"",'Fit',"",'etaNorm',NaN,'MergedNominalCountNLL',NaN, ...
    'WeibullNativeNLL',NaN,'DeltaNLLvsWeibull',NaN,'JointImprovement',NaN, ...
    'DiagnosticFlag',false,'OrderingEnforced',false,'OrderingActive',false,'Converged',false);
totals = repmat(total,4,1); indexTotal = 0;
stages = {'constrained','joint'};
weibull = sum(arrayfun(@(c) c.weibull.nativeRescoredNLL,clusters));
for d = 1:2
    h = fit.hypotheses(d);
    for stage = 1:2
        f = h.(stages{stage});
        for c = 1:3
            index = index+1; b = f.clusters(c); p = b.parameters;
            rows(index).Decoder = string(h.name); rows(index).Fit = string(stages{stage});
            rows(index).PowerCluster = c; rows(index).PowerMedian_mW = clusters(c).power.median;
            rows(index).PowerMin_mW = clusters(c).power.min; rows(index).PowerMax_mW = clusters(c).power.max;
            rows(index).VisualGain = p.visualGain; rows(index).Sigma = p.sigma;
            rows(index).gOpto = p.gOpto; rows(index).etaNorm = p.etaNorm;
            a = h.constrained.clusters(c).parameters;
            rows(index).GainRatioToA = p.visualGain/a.visualGain;
            rows(index).SigmaRatioToA = p.sigma/a.sigma;
            rows(index).BaselineNLL = b.conditionNLL(1); rows(index).CongruentNLL = b.conditionNLL(2);
            rows(index).IncongruentNLL = b.conditionNLL(3); rows(index).MergedNominalCountNLL = b.totalNLL;
            rows(index).WeibullNativeNLL = clusters(c).weibull.nativeRescoredNLL;
            rows(index).WeibullLegacyBinnedNLL = clusters(c).weibull.legacyBinnedNLL;
            rows(index).DeltaNLLvsWeibull = b.totalNLL-clusters(c).weibull.nativeRescoredNLL;
            rows(index).GainBound = b.boundHits(1); rows(index).SigmaBound = b.boundHits(2);
            rows(index).gOptoBound = b.boundHits(3); rows(index).etaNormBound = b.boundHits(4);
            rows(index).Converged = f.converged;
        end
        indexTotal = indexTotal+1;
        totals(indexTotal).Decoder = string(h.name); totals(indexTotal).Fit = string(stages{stage});
        totals(indexTotal).etaNorm = f.etaNorm; totals(indexTotal).MergedNominalCountNLL = f.totalNLL;
        totals(indexTotal).WeibullNativeNLL = weibull; totals(indexTotal).DeltaNLLvsWeibull = f.totalNLL-weibull;
        totals(indexTotal).JointImprovement = h.NLLImprovement; totals(indexTotal).DiagnosticFlag = h.diagnosticFlag;
        totals(indexTotal).OrderingEnforced = fit.orderedGOpto; totals(indexTotal).OrderingActive = f.orderingActive;
        totals(indexTotal).Converged = f.converged;
    end
end
rows = struct2table(rows); totals = struct2table(totals);
end
