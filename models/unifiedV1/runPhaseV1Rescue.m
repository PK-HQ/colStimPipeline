function rescue = runPhaseV1Rescue(sourceFile,options)
% Opto-only continuation from a production result or completed-restarts.mat.
if nargin<2, options = struct(); end
settings = struct('Targets',{{'FeatureSFPhase',.70;'Columnar',.80; ...
    'FeatureSFPhase',.80;'Columnar',1;'FeatureSF',1}}, ...
    'NumRandomStarts',0,'AdditionalOptoStarts',zeros(0,4));
for name = fieldnames(options)'
    assert(isfield(settings,name{1}),'Unknown rescue option: %s',name{1});
    settings.(name{1}) = options.(name{1});
end
validateattributes(settings.NumRandomStarts,{'numeric'},{'scalar','integer','nonnegative','finite'});
validateattributes(settings.AdditionalOptoStarts,{'numeric'},{'2d','real','finite'});
assert(size(settings.AdditionalOptoStarts,2)==4,'AdditionalOptoStarts must have four columns.');
targets = settings.Targets;
assert(iscell(targets) && size(targets,2)==2 && ~isempty(targets),'Targets must be an N-by-2 decoder/fraction cell array.');
sourceFile = char(sourceFile);
if isfolder(sourceFile)
    folder = sourceFile; sourceFile = fullfile(folder,'results.mat');
    if ~isfile(sourceFile), sourceFile = fullfile(folder,'completed-restarts.mat'); end
end
archive = load(sourceFile,'result'); source = archive.result; clear archive
assert(all(isfield(source,{'config','clusters','baselines'})), ...
    'Production result must contain configuration, observations and shared baselines.');
cfg = source.config; clusters = source.clusters;
assert(isequal(cfg.PrimaryDecoders,{'Columnar','FeatureSF','FeatureSFPhase'}));
candidates = {};
if isfield(source,'restarts'), candidates = source.restarts(:); end
if isfield(source,'best'), candidates = [candidates;source.best(:)]; end
assert(~isempty(candidates),'No saved opto fits in this production result.');
valid = cellfun(@(b) isstruct(b) && isfield(b,'status') && strcmp(b.status,'complete') && ...
    isfinite(b.totalNLL),candidates);
candidates = candidates(valid);
assert(~isempty(candidates),'No completed finite production fits.');
assert(all(cellfun(@(b) isfield(b,'noiseParameterization') && ...
    strcmp(b.noiseParameterization,'sigmaRel-v1'),candidates)), ...
    'phaseV1:StaleCheckpoint','Rescue requires sigmaRel-v1 production checkpoints.');
best = {}; % One incumbent per saved decoder/fraction, keyed explicitly.
for j = 1:numel(candidates)
    b = candidates{j}; k = cellIndex(best,b.decoder,b.fComplex);
    if isempty(k), best{end+1,1} = b; %#ok<AGROW>
    elseif b.totalNLL<best{k}.totalNLL, best{k} = b;
    end
end
targetIndex = zeros(size(targets,1),1);
for t = 1:size(targets,1)
    decoder = char(targets{t,1}); fraction = targets{t,2};
    assert(ismember(decoder,cfg.PrimaryDecoders));
    validateattributes(fraction,{'numeric'},{'scalar','real','finite'});
    assert(~(strcmp(decoder,'FeatureSFPhase') && fraction==1), ...
        'Rescue FeatureSF at fComplex=1; FeatureSFPhase is the identical readout.');
    k = cellIndex(best,decoder,fraction);
    assert(isscalar(k),'Missing production incumbent for %s %.2f.',decoder,fraction);
    targetIndex(t) = k;
end
assert(numel(unique(targetIndex))==numel(targetIndex),'Duplicate rescue targets.');
original = best;
baselines = source.baselines; clear source
% Joint fitting would violate the rescue's frozen-baseline contract.
fitCfg = cfg; fitCfg.RunJointDiagnostic = false;
modelDir = fileparts(mfilename('fullpath')); root = fileparts(fileparts(modelDir));
oldPath = path; cleanup = onCleanup(@() path(oldPath)); %#ok<NASGU>
addpath(modelDir,root);
limits = buildUnifiedV1Params();
extra = settings.AdditionalOptoStarts;
assert(all(extra(:,1:3)>=cfg.GOptoBounds(1) & extra(:,1:3)<=cfg.GOptoBounds(2),'all') && ...
    all(diff(extra(:,1:3),1,2)>=0,'all') && ...
    all(extra(:,4)>=0 & extra(:,4)<=limits.etaNormBounds(2)), ...
    'Explicit starts must obey the existing opto bounds and monotonic ordering.');
outputDir = fullfile(root,'outputs','unifiedV1PhaseRescue', ...
    ['rescue-' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);
assert(~isfolder(outputDir)); mkdir(outputDir);
rescue = struct('sourceFile',sourceFile,'sourceConfig',cfg,'fitConfig',fitCfg, ...
    'settings',settings,'outputDir',outputDir,'status','building encoder', ...
    'attempts',{{}},'best',{original(targetIndex)},'allComplexPredictionError',NaN);
row = struct('Decoder',"",'FComplex',NaN,'InitializationSource',"", ...
    'InitialNLL',NaN,'FinalNLL',Inf,'Improvement',NaN,'ExistingBestNLL',NaN, ...
    'ImprovementVsExisting',NaN,'ImprovedExisting',false,'ExitFlag',NaN, ...
    'Converged',false,'BaselineConverged',false,'gOpto1',NaN,'gOpto2',NaN, ...
    'gOpto3',NaN,'etaNorm',NaN,'OrderingActive',false,'Status',"",'Error',"",'Checkpoint',"");
rows = repmat(row,0,1);
comparison = repmat(struct('Decoder',"",'FComplex',NaN,'OriginalNLL',NaN, ...
    'SelectedNLL',NaN,'Improvement',NaN,'Improved',false,'SelectedCheckpoint',""),numel(targetIndex),1);
fprintf('Rescue: %d selected cells; saved baselines only; sequential opto continuation.\n',numel(targetIndex));
fprintf('Unchanged opto MaxIter=MaxFunEvals=%d; TolX=TolFun=%g. Source: %s\n',cfg.OptoEvaluations,cfg.Tolerance,sourceFile);
base = buildPhaseV1Encoder();
for t = 1:numel(targetIndex)
    k = targetIndex(t); incumbent = original{k};
    cache = buildPhaseV1Cache(base,incumbent.fComplex,incumbent.decoder);
    b = cellIndex(baselines,incumbent.decoder,incumbent.fComplex);
    assert(isscalar(b),'Missing/duplicate target baseline calibration.');
    baseline = baselines{b};
    assert(strcmp(baseline.status,'complete') && baseline.restart==0 && ...
        strcmp(baseline.noiseParameterization,'sigmaRel-v1'));
    assert(isequal(incumbent.parameters(1:6),baseline.parameters) && ...
        isequal(incumbent.canonicalVisualDV,cache.canonicalVisualDV) && ...
        isequal(baseline.canonicalVisualDV,cache.canonicalVisualDV), ...
        'Saved baseline or encoder differs from the production incumbent.');
    reproduced = score(cache,clusters,incumbent.parameters);
    assert(abs(reproduced-incumbent.totalNLL)<=1e-8*max(1,abs(incumbent.totalNLL)), ...
        'phaseV1:RescueSourceMismatch','Production NLL does not reproduce; rescue stopped.');
    if incumbent.fComplex==1 && isnan(rescue.allComplexPredictionError)
        rescue.allComplexPredictionError = checkAllComplex(base,clusters,incumbent.parameters);
    end
    starts = struct('parameters',incumbent.parameters(7:10),'source','same-cell production best');
    lower = find(cellfun(@(x) strcmp(x.decoder,incumbent.decoder) && x.fComplex<incumbent.fComplex,best));
    if ~isempty(lower)
        [~,i] = max(cellfun(@(x) x.fComplex,best(lower))); donor = best{lower(i)};
        starts(end+1) = donorStart(donor,'nearest lower fraction'); %#ok<AGROW>
    end
    d = find(strcmp(cfg.PrimaryDecoders,incumbent.decoder));
    if d>1
        donorIndex = cellIndex(best,cfg.PrimaryDecoders{d-1},incumbent.fComplex);
        if ~isempty(donorIndex), starts(end+1) = donorStart(best{donorIndex},'less-restricted decoder'); end %#ok<AGROW>
    end
    for j = 1:size(settings.AdditionalOptoStarts,1)
        starts(end+1) = struct('parameters',settings.AdditionalOptoStarts(j,:), ... %#ok<AGROW>
            'source',sprintf('explicit deterministic start %d',j));
    end
    stream = RandStream('mt19937ar','Seed',cfg.Seed+1000*d+round(100*incumbent.fComplex));
    for j = 1:settings.NumRandomStarts
        u = rand(stream,1,4);
        values = [sort(expm1(u(1:3)*log1p(cfg.GOptoBounds(2)))),u(4)*limits.etaNormBounds(2)];
        starts(end+1) = struct('parameters',values,'source',sprintf('seeded random start %d',j)); %#ok<AGROW>
    end
    for j = 1:numel(starts)
        checkpoint = fullfile(outputDir,sprintf('rescue-%s-f%03d-start%02d.mat', ...
            incumbent.decoder,round(100*incumbent.fComplex),j));
        fit = phaseV1FitJob(cache,clusters,fitCfg,j,checkpoint,baseline,starts(j));
        r = row; r.Decoder = string(incumbent.decoder); r.FComplex = incumbent.fComplex;
        r.InitializationSource = string(starts(j).source); r.InitialNLL = fit.initialNLL;
        r.FinalNLL = fit.totalNLL; r.Improvement = fit.initialNLL-fit.totalNLL;
        r.ExistingBestNLL = incumbent.totalNLL; r.ImprovementVsExisting = incumbent.totalNLL-fit.totalNLL;
        r.ExitFlag = fit.exitflag; r.BaselineConverged = all(baseline.baselineExitflag>0);
        r.Status = string(fit.status); r.Error = string(fit.error); r.Checkpoint = string(checkpoint);
        if strcmp(fit.status,'complete')
            assert(isequal(fit.parameters(1:6),baseline.parameters),'Rescue changed frozen baseline.');
            assert(fit.totalNLL<=fit.initialNLL+1e-8*max(1,abs(fit.initialNLL)), ...
                'Rescue fit worsened its starting likelihood.');
            r.Converged = fit.exitflag>0; r.OrderingActive = fit.orderingActive;
            r.gOpto1 = fit.parameters(7); r.gOpto2 = fit.parameters(8); r.gOpto3 = fit.parameters(9);
            r.etaNorm = fit.parameters(10); r.ImprovedExisting = fit.totalNLL<incumbent.totalNLL;
            if fit.totalNLL<best{k}.totalNLL, best{k} = fit; end
        end
        rows(end+1,1) = r; rescue.attempts{end+1,1} = fit; %#ok<AGROW>
        rescue.best{t} = best{k}; rescue.summary = struct2table(rows);
        rescue.status = sprintf('target %d start %d complete',t,j);
        save(fullfile(outputDir,'rescue-results.mat'),'rescue','-v7.3');
        writetable(rescue.summary,fullfile(outputDir,'rescue-attempts.csv'));
        fprintf('%s %.2f [%s]: %.9g -> %.9g; versus original %+g; exit %d.\n', ...
            incumbent.decoder,incumbent.fComplex,starts(j).source,r.InitialNLL,r.FinalNLL, ...
            r.ImprovementVsExisting,r.ExitFlag);
    end
    assert(best{k}.totalNLL<=incumbent.totalNLL,'A better incumbent must never be replaced.');
    comparison(t).Decoder = string(incumbent.decoder); comparison(t).FComplex = incumbent.fComplex;
    comparison(t).OriginalNLL = incumbent.totalNLL; comparison(t).SelectedNLL = best{k}.totalNLL;
    comparison(t).Improvement = incumbent.totalNLL-best{k}.totalNLL;
    comparison(t).Improved = best{k}.totalNLL<incumbent.totalNLL;
    comparison(t).SelectedCheckpoint = string(best{k}.checkpoint);
    rescue.comparison = struct2table(comparison(1:t));
    save(fullfile(outputDir,'rescue-results.mat'),'rescue','-v7.3');
    writetable(rescue.comparison,fullfile(outputDir,'rescue-comparison.csv'));
    clear cache
end
rescue.status = 'complete'; save(fullfile(outputDir,'rescue-results.mat'),'rescue','-v7.3');
disp(rescue.summary); disp(rescue.comparison); fprintf('Separate rescue results: %s\n',outputDir);
end

function index = cellIndex(fits,decoder,fraction)
index = find(cellfun(@(x) strcmp(x.decoder,decoder) && x.fComplex==fraction,fits));
assert(numel(index)<=1,'Duplicate decoder/fraction records.');
end

function start = donorStart(donor,kind)
start = struct('parameters',donor.parameters(7:10), ...
    'source',sprintf('%s: %s %.2f (%s)',kind,donor.decoder,donor.fComplex,donor.checkpoint));
end

function nll = score(cache,clusters,q)
nll = 0;
for c = 1:3
    par = struct('visualGain',q(c),'sigma',q(c+3)*abs(cache.canonicalVisualDV), ...
        'gOpto',q(c+6),'etaNorm',q(10));
    pc = predictPhaseV1(cache,clusters(c).data.x,par);
    nll = nll+unifiedV1Likelihood(pc,clusters(c).data,1:3);
end
end

function difference = checkAllComplex(base,clusters,q)
sf = buildPhaseV1Cache(base,1,'FeatureSF'); sharp = buildPhaseV1Cache(base,1,'FeatureSFPhase');
for name = {'index','C','S','QC','QS','O','QO','G50','canonicalVisualDV','pairingTargets'}
    assert(isequal(sf.(name{1}),sharp.(name{1})),'All-complex feature caches differ.');
end
difference = 0;
for c = 1:3
    x = unique([clusters(c).data.x(:)' 0 20 100]);
    par = struct('visualGain',q(c),'sigma',q(c+3)*abs(sf.canonicalVisualDV), ...
        'gOpto',q(c+6),'etaNorm',q(10));
    first = predictPhaseV1(sf,x,par); second = predictPhaseV1(sharp,x,par);
    assert(isequal(first,second),'FeatureSF/FeatureSFPhase fComplex=1 predictions must be identical.');
    difference = max(difference,max(abs(first-second),[],'all'));
end
end
