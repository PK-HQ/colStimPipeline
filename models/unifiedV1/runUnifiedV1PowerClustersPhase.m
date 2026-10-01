function result = runUnifiedV1PowerClustersPhase(options)
% New phase-aware analysis; default is a bounded full-resolution smoke fit.
if nargin==0, options = struct(); end
if isfield(options,'Mode'), mode = options.Mode; else, mode = 'smoke'; end
configFunction = which('phaseV1Config');
cfg = phaseV1Config(mode,options);
requestedFields = fieldnames(options);
for k = 1:numel(requestedFields)
    name = requestedFields{k};
    assert(isequaln(cfg.(name),options.(name)), ...
        'phaseV1:ConfigOverride','Caller-supplied %s was changed while resolving configuration.',name);
end
validateattributes(cfg.FComplex,{'numeric'},{'vector','nonempty','real','finite'});
assert(all(ismember(cfg.FComplex,[.5 .7 .8 1])) && numel(unique(cfg.FComplex))==numel(cfg.FComplex));
assert(ismember(cfg.PrimaryFComplex,cfg.FComplex),'Primary fraction must be included.');
validateattributes(cfg.NumWorkers,{'numeric'},{'scalar','integer','positive'});
validateattributes(cfg.NumRestarts,{'numeric'},{'scalar','integer','positive'});
assert(isequal(cfg.PrimaryDecoders,{'Columnar','FeatureSF','FeatureSFPhase'}), ...
    'The primary comparison requires Columnar, FeatureSF and FeatureSFPhase.');
validateattributes(cfg.VisualGainBounds,{'numeric'},{'vector','numel',2,'positive','increasing'});
validateattributes(cfg.SigmaRelBounds,{'numeric'},{'vector','numel',2,'positive','finite','increasing'});
validateattributes(cfg.GOptoBounds,{'numeric'},{'vector','numel',2,'nonnegative','finite','increasing'});
assert(cfg.GOptoBounds(1)==0,'gOpto must retain its zero lower bound.');
modelDir = fileparts(mfilename('fullpath')); root = fileparts(fileparts(modelDir));
oldPath = path; cleanup = onCleanup(@() path(oldPath)); %#ok<NASGU>
addpath(modelDir,root,fullfile(root,'psychometrics'));
decoders = cfg.PrimaryDecoders;
if cfg.IncludeMatchedFilterControl, decoders{end+1} = 'VisualMatchedFilter'; end
expectedPrimaryJobs = numel(cfg.PrimaryDecoders)*numel(cfg.FComplex)*cfg.NumRestarts;
expectedBaselines = numel(decoders)*numel(cfg.FComplex);
expectedJobs = expectedBaselines*cfg.NumRestarts;
sourceFiles = struct('runner',mfilename('fullpath'),'config',configFunction);
fprintf('Phase runner: %s\nConfiguration function: %s\n',sourceFiles.runner,sourceFiles.config);
fprintf('FComplex: %s\nPrimaryFComplex: %g\nNumRestarts: %d\nNumWorkers requested: %d\n', ...
    mat2str(cfg.FComplex),cfg.PrimaryFComplex,cfg.NumRestarts,cfg.NumWorkers);
fprintf('Expected baseline calibrations: %d\nExpected opto jobs: %d\n',expectedBaselines,expectedJobs);
pool = []; actualWorkers = 0;
if cfg.UseParallel && cfg.RunFits
    pool = gcp('nocreate');
    if ~isempty(pool) && pool.NumWorkers~=cfg.NumWorkers
        fprintf('Replacing incompatible %s pool: %d workers -> %d requested.\n', ...
            class(pool),pool.NumWorkers,cfg.NumWorkers);
        delete(pool); pool = [];
    end
    if isempty(pool), pool = parpool('Processes',cfg.NumWorkers); end
    assert(pool.NumWorkers==cfg.NumWorkers,'phaseV1:PoolSize', ...
        'Requested %d workers but obtained %d.',cfg.NumWorkers,pool.NumWorkers);
    actualWorkers = pool.NumWorkers;
end
fprintf('NumWorkers actual: %d (UseParallel=%d, RunFits=%d).\n',actualWorkers,cfg.UseParallel,cfg.RunFits);
[clusters,metadata] = loadPhaseV1Clusters(cfg);
outputDir = fullfile(root,'outputs','unifiedV1Phase', ...
    ['Chip-L-' cfg.Mode '-' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);
assert(~isfolder(outputDir)); mkdir(outputDir);
result = struct('config',cfg,'clusters',clusters,'metadata',metadata,'outputDir',outputDir, ...
    'status','building full-resolution encoder');
result.requestedConfig = options; result.sourceFiles = sourceFiles;
result.dispatch = struct('expectedBaselines',expectedBaselines,'expectedJobs',expectedJobs, ...
    'expectedPrimaryJobs',expectedPrimaryJobs,'requestedWorkers',cfg.NumWorkers,'actualWorkers',actualWorkers);
base = buildPhaseV1Encoder();
caches = cell(numel(cfg.FComplex)*numel(decoders),1); index = 0;
for f = cfg.FComplex(:)'
    for d = 1:numel(decoders)
        index = index+1; caches{index} = buildPhaseV1Cache(base,f,decoders{d});
    end
end
assert(numel(caches)==expectedBaselines && index==expectedBaselines,'phaseV1:CacheCount','Incomplete cache grid.');
cacheFractions = cellfun(@(c) c.fComplex,caches);
assert(isequal(sort(unique(cacheFractions(:))),sort(cfg.FComplex(:))), ...
    'phaseV1:FractionMismatch','Cached fractions do not match the requested fraction list.');
for f = cfg.FComplex(:)'
    for d = 1:numel(decoders)
        assert(nnz(cellfun(@(c) c.fComplex==f && strcmp(c.decoder,decoders{d}),caches))==1, ...
            'phaseV1:CacheGrid','Each requested decoder/fraction must have exactly one cache.');
    end
end
result.memoryAudit = auditCaches(base,caches,cfg);
result.unitProjectionTable = projectionTable(caches);
result.unitProjections = cellfun(@(c) c.unitProjection,caches,'UniformOutput',false);
result.geometry = base.columnGeometry;
result.geometry.spatialReadout = base.spatialReadoutConvention;
result.geometry.decoderSpatialWeight = base.spatialEnvelope;
result.geometry.decoderSigmaDegrees = base.params.stimulusSigmaDegrees;
result.geometry.decoderSigmaMM = base.params.stimulusSigmaDegrees*base.params.pixelsPerDegree*base.params.mmPerPixel;
result.geometry.simulatedColumns = 20; result.geometry.simpleScale = base.simpleScale;
result.geometry.phases = base.phases; result.geometry.params = base.params;
result.responseScaling = base.responseScaling;
result.responseScalingTable = base.responseScaling.canonicalDiagnostics;
disp(result.responseScalingTable);
writetable(result.responseScalingTable,fullfile(outputDir,'canonical-response-scaling.csv'));
fprintf('Fixed visual class scaling: complex=1, simple=%.9g; 100%% contrast, 2 cpd, phase 0, equal V0/V90 means.\n',base.simpleScale);
result.clusterMetadataSummary = metadataTable(clusters);
disp(result.unitProjectionTable); disp(result.clusterMetadataSummary);
writetable(result.unitProjectionTable,fullfile(outputDir,'unit-perturbation-projections.csv'));
writetable(result.clusterMetadataSummary,fullfile(outputDir,'cluster-metadata-summary.csv'));
result.selfTests = testPhaseV1(base,caches,clusters,outputDir,cfg);
if cfg.MakePlots
    result.forwardDiagnosticPaths = plotPhaseV1Forward(base,caches,cfg.PrimaryFComplex,outputDir);
end
result.status = 'self-tests passed';
save(fullfile(outputDir,'prepared.mat'),'result','-v7.3');
if ~cfg.RunFits
    fprintf('Self-tests only completed: %s\n',outputDir);
    return
end
jobs = repmat(struct('cacheIndex',0,'restart',0,'checkpoint',''),numel(caches)*cfg.NumRestarts,1);
index = 0;
for c = 1:numel(caches)
    for restart = 1:cfg.NumRestarts
        index = index+1; jobs(index).cacheIndex = c; jobs(index).restart = restart;
        jobs(index).checkpoint = fullfile(outputDir,sprintf('restart-%s-f%03d-r%02d.mat', ...
            caches{c}.decoder,round(100*caches{c}.fComplex),restart));
    end
end
baselineJobs = repmat(struct('cacheIndex',0,'checkpoint',''),numel(caches),1);
for c = 1:numel(caches)
    baselineJobs(c).cacheIndex = c;
    baselineJobs(c).checkpoint = fullfile(outputDir,sprintf('baseline-%s-f%03d.mat', ...
        caches{c}.decoder,round(100*caches{c}.fComplex)));
end
numJobs = numel(jobs);
assert(numJobs==expectedJobs && numel(baselineJobs)==expectedBaselines, ...
    'phaseV1:JobCount','Dispatch counts differ from the effective configuration.');
isPrimary = cellfun(@(c) ismember(c.decoder,cfg.PrimaryDecoders),caches);
assert(nnz(isPrimary([jobs.cacheIndex]))==expectedPrimaryJobs, ...
    'phaseV1:PrimaryJobCount','Primary jobs must equal decoders x fractions x restarts.');
if ~cfg.IncludeMatchedFilterControl
    assert(numJobs==numel(cfg.PrimaryDecoders)*numel(cfg.FComplex)*cfg.NumRestarts);
end
for c = 1:numel(caches)
    assert(isequal(sort([jobs([jobs.cacheIndex]==c).restart]),1:cfg.NumRestarts), ...
        'phaseV1:RestartGrid','Every cache must have exactly the requested restarts.');
end
assert(isequaln(cfg,result.config),'phaseV1:ConfigChanged','Configuration changed before dispatch.');
result.jobs = jobs; result.baselineJobs = baselineJobs; result.status = 'calibrating shared baselines';
save(fullfile(outputDir,'run-manifest.mat'),'result','-v7.3');
completed = cell(numel(jobs),1);
calibrations = cell(numel(caches),1);
if cfg.UseParallel
    assert(isvalid(pool) && pool.NumWorkers==cfg.NumWorkers, ...
        'phaseV1:PoolSize','Worker pool changed before dispatch.');
    fprintf('Dispatching with %s pool, %d requested / %d actual workers; no nested parallelism.\n', ...
        class(pool),cfg.NumWorkers,pool.NumWorkers);
    workerFiles = {'phaseV1FitJob.m','predictPhaseV1.m','buildUnifiedV1Params.m','unifiedV1Likelihood.m'};
    addAttachedFiles(pool,cellfun(@(f) fullfile(modelDir,f),workerFiles,'UniformOutput',false));
    shared = parallel.pool.Constant(caches); release = onCleanup(@() delete(shared)); %#ok<NASGU>
    parfor c = 1:numel(caches)
        local = shared.Value;
        calibrations{c} = phaseV1FitJob(local{c},clusters,cfg,0,baselineJobs(c).checkpoint);
    end
else
    for c = 1:numel(caches)
        calibrations{c} = phaseV1FitJob(caches{c},clusters,cfg,0,baselineJobs(c).checkpoint);
        if ~strcmp(calibrations{c}.status,'complete')
            error('phaseV1:BaselineFailed','%s',calibrations{c}.error);
        end
    end
end
result.baselines = calibrations; result.status = 'shared baseline jobs returned';
save(fullfile(outputDir,'baseline-calibrations.mat'),'result','-v7.3');
for c = 1:numel(caches)
    assert(strcmp(calibrations{c}.status,'complete') && isfinite(calibrations{c}.totalNLL), ...
        'Shared baseline failed for %s fComplex %.2f: %s',caches{c}.decoder,caches{c}.fComplex,calibrations{c}.error);
    if any(calibrations{c}.baselineExitflag<=0)
        warning('phaseV1:BaselineNotConverged','%s fComplex %.2f baseline flags %s; shared calibration is finite but not fully converged.', ...
            caches{c}.decoder,caches{c}.fComplex,mat2str(calibrations{c}.baselineExitflag));
    end
end
result.status = 'fitting opto restarts with shared baselines';
save(fullfile(outputDir,'run-manifest.mat'),'result','-v7.3');
if cfg.UseParallel
    parfor j = 1:numel(jobs)
        local = shared.Value; c = jobs(j).cacheIndex;
        completed{j} = phaseV1FitJob(local{c},clusters,cfg,jobs(j).restart,jobs(j).checkpoint,calibrations{c});
    end
else
    for j = 1:numel(jobs)
        c = jobs(j).cacheIndex;
        completed{j} = phaseV1FitJob(caches{c},clusters,cfg,jobs(j).restart,jobs(j).checkpoint,calibrations{c});
        if ~strcmp(completed{j}.status,'complete')
            error('phaseV1:FitFailed','%s',completed{j}.error);
        end
    end
end
for j = 1:numel(jobs)
    if strcmp(completed{j}.status,'complete')
        assert(isequal(completed{j}.parameters(1:6),calibrations{jobs(j).cacheIndex}.parameters), ...
            'Restarts must reuse identical baseline parameters.');
    end
end
result.restarts = completed; result.status = 'restart jobs returned';
save(fullfile(outputDir,'completed-restarts.mat'),'result','-v7.3');
result.best = cell(numel(caches),1);
for c = 1:numel(caches)
    candidates = find([jobs.cacheIndex]==c);
    good = candidates(cellfun(@(x) strcmp(x.status,'complete') && isfinite(x.totalNLL),completed(candidates)));
    assert(~isempty(good),'No completed restart for %s fComplex %.2f.',caches{c}.decoder,caches{c}.fComplex);
    [~,winner] = min(cellfun(@(x) x.totalNLL,completed(good)));
    result.best{c} = completed{good(winner)};
end
[result.summary,result.comparison] = phaseV1Summary(result);
result.dense = cell(size(caches));
for c = 1:numel(caches)
    q = result.best{c}.parameters;
    dense = repmat(struct('x',[],'PC',[],'details',[]),3,1);
    for cluster = 1:3
        x = linspace(0,max(100,max(clusters(cluster).data.x)),cfg.DensePoints);
        par = struct('visualGain',q(cluster),'sigma',result.best{c}.sigmaRaw(cluster),'gOpto',q(cluster+6),'etaNorm',q(10));
        [pc,details] = predictPhaseV1(caches{c},x,par);
        dense(cluster).x = x; dense(cluster).PC = pc; dense(cluster).details = details;
    end
    result.dense{c} = dense;
end
result.unitProjections = cellfun(@(c) c.unitProjection,caches,'UniformOutput',false);
if cfg.NativeRobustness
    result.nativeRobustness = nativeScores(result,caches,metadata.nativeClusters);
end
if cfg.SaveFullPopulation, result.encoder = base; end
result.status = 'fits and compact predictions complete';
save(fullfile(outputDir,'results.mat'),'result','-v7.3');
writetable(result.summary,fullfile(outputDir,'cluster-parameters.csv'));
writetable(result.comparison,fullfile(outputDir,'model-comparison.csv'));
for c = 1:3, writetable(clusters(c).perBlock,fullfile(outputDir,sprintf('cluster-%d-metadata.csv',c))); end
if cfg.MakePlots, result.figurePaths = plotPhaseV1(result,base,caches); end
result.status = 'complete'; save(fullfile(outputDir,'results.mat'),'result','-v7.3');
disp(result.summary); disp(result.comparison); fprintf('Phase results: %s\n',outputDir);
end

function audit = auditCaches(base,caches,cfg)
value = base; info = whos('value'); baseBytes = info.bytes;
bytes = zeros(numel(caches),1); names = strings(numel(caches),1);
timing = bytes;
for c = 1:numel(caches)
    value = caches{c}; info = whos('value'); bytes(c) = info.bytes;
    names(c) = sprintf('%s f=%.2f',value.decoder,value.fComplex);
    timer = tic;
    predictPhaseV1(value,0:5:100,struct('visualGain',1,'sigma',.5,'gOpto',1,'etaNorm',1));
    timing(c) = toc(timer);
end
audit = struct('baseMiB',baseBytes/2^20,'cacheMiB',sum(bytes)/2^20, ...
    'perCache',table(names,bytes/2^20,timing,'VariableNames',{'Cache','MiB','One21ContrastPredictionSeconds'}), ...
    'workerCacheMiB',sum(bytes)/2^20,'deterministic',true,'spatialPixels',101, ...
    'estimatedDriverPlusWorkersMiB',(baseBytes+(1+cfg.UseParallel*cfg.NumWorkers)*sum(bytes))/2^20);
disp(audit.perCache);
fprintf('Base %.2f MiB; fixed readout caches %.2f MiB; estimated driver+requested workers %.2f MiB (excludes MATLAB worker overhead).\n', ...
    audit.baseMiB,audit.cacheMiB,audit.estimatedDriverPlusWorkersMiB);
fprintf('Full 101x101 grid; 2 orientations, 4 SF, 4 simple phases + complex class. Exact cached contrast algebra; no MC/filtering in optimizers.\n');
fprintf('%d shared baseline calibrations (6 parameters each), then %d opto jobs (4 parameters each). Joint diagnostic: %d.\n', ...
    numel(caches),numel(caches)*cfg.NumRestarts,cfg.RunJointDiagnostic);
fprintf('Baseline initialization: original start + fixed 3x3 screening grid per cluster; one local optimizer with unchanged limits.\n');
fprintf('fminsearch MaxIter=MaxFunEvals: baseline %d per cluster, opto %d, optional joint %d; TolX=TolFun=%g.\n', ...
    cfg.BaselineEvaluations,cfg.OptoEvaluations,cfg.JointEvaluations,cfg.Tolerance);
fprintf('%d primary decoders x %d complex fractions x %d restarts = %d primary jobs; %d total with optional controls.\n', ...
    numel(cfg.PrimaryDecoders),numel(cfg.FComplex),cfg.NumRestarts, ...
    numel(cfg.PrimaryDecoders)*numel(cfg.FComplex)*cfg.NumRestarts,numel(caches)*cfg.NumRestarts);
end

function scores = nativeScores(result,caches,clusters)
scores = nan(numel(caches),3);
for j = 1:numel(caches)
    q = result.best{j}.parameters;
    for c = 1:3
        data = clusters(c).data; pc = nan(size(data.y));
        par = struct('visualGain',q(c),'sigma',result.best{j}.sigmaRaw(c),'gOpto',q(c+6),'etaNorm',q(10));
        for condition = 1:3
            prediction = predictPhaseV1(caches{j},data.xByCondition{condition},par,condition);
            pc(condition,data.valid(condition,:)) = prediction(condition,:);
        end
        scores(j,c) = unifiedV1Likelihood(pc,data);
    end
end
end

function rows = projectionTable(caches)
empty = struct('Decoder',"",'FComplex',NaN,'SimpleMass',NaN,'ComplexMass',NaN, ...
    'T0Projection',NaN,'T90Projection',NaN,'CanonicalVisualDV',NaN, ...
    'T0RelativeToVisual',NaN,'T90RelativeToVisual',NaN,'T0PoolMean',NaN,'T90PoolMean',NaN, ...
    'T0RawMagnitudeRank',NaN,'T90RawMagnitudeRank',NaN, ...
    'T0RelativeMagnitudeRank',NaN,'T90RelativeMagnitudeRank',NaN);
rows = repmat(empty,numel(caches),1);
for j = 1:numel(caches)
    c = caches{j}; rows(j).Decoder = string(c.decoder); rows(j).FComplex = c.fComplex;
    rows(j).SimpleMass = 1-c.fComplex; rows(j).ComplexMass = c.fComplex;
    rows(j).T0Projection = c.unitProjection.T0; rows(j).T90Projection = c.unitProjection.T90;
    rows(j).CanonicalVisualDV = c.canonicalVisualDV;
    rows(j).T0RelativeToVisual = c.unitProjection.T0RelativeToVisual;
    rows(j).T90RelativeToVisual = c.unitProjection.T90RelativeToVisual;
    rows(j).T0PoolMean = c.unitProjection.poolT0; rows(j).T90PoolMean = c.unitProjection.poolT90;
end
rows = struct2table(rows);
metrics = {'T0Projection','T90Projection','T0RelativeToVisual','T90RelativeToVisual'};
ranks = {'T0RawMagnitudeRank','T90RawMagnitudeRank','T0RelativeMagnitudeRank','T90RelativeMagnitudeRank'};
for fraction = unique(rows.FComplex)'
    use = rows.FComplex==fraction & ismember(rows.Decoder,["Columnar","FeatureSF","FeatureSFPhase"]);
    for k = 1:4
        values = abs(rows{use,metrics{k}});
        rows{use,ranks{k}} = 1+sum(values'>values,2); % Largest magnitude first; exact ties share rank.
    end
end
fprintf('Unit projection ranks: measured absolute magnitude, 1=largest; exact ties share rank. No ordering enforced.\n');
end

function out = metadataTable(clusters)
out = table((1:3)','VariableNames',{'PowerCluster'});
for quantity = {'columns','Ptotal','PtotalPerColumn'}
    for statistic = {'mean','SD','min','max'}
        out.([quantity{1} '_' statistic{1}]) = ...
            arrayfun(@(c) c.metadata.(quantity{1}).(statistic{1}),clusters);
    end
end
end
