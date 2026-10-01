function result = finalizePhaseV1(productionFile,rescueFile,options)
% Select converged fits and rebuild figures without fitting or source writes.
if nargin<3, options = struct(); end
settings = struct('NLLTolerance',1e-6);
for name = fieldnames(options)'
    assert(isfield(settings,name{1}),'Unknown finalization option: %s',name{1});
    settings.(name{1}) = options.(name{1});
end
validateattributes(settings.NLLTolerance,{'numeric'},{'scalar','real','finite','positive'});
productionFile = char(productionFile); rescueFile = char(rescueFile);
if isfolder(productionFile), productionFile = fullfile(productionFile,'results.mat'); end
if isfolder(rescueFile), rescueFile = fullfile(rescueFile,'rescue-results.mat'); end
archive = load(productionFile,'result'); production = archive.result;
archive = load(rescueFile,'rescue'); rescue = archive.rescue; clear archive
assert(strcmp(production.status,'complete') && strcmp(rescue.status,'complete'), ...
    'Finalization requires completed production and rescue outputs.');
assert(isequaln(production.config,rescue.sourceConfig), ...
    'Production configuration does not match the rescue source configuration.');
cfg = production.config; clusters = production.clusters;
fits = [production.restarts(:);production.best(:);rescue.attempts(:)];
sources = [repmat("production",numel(production.restarts)+numel(production.best),1); ...
    repmat("rescue",numel(rescue.attempts),1)];
decoders = cfg.PrimaryDecoders;
if cfg.IncludeMatchedFilterControl, decoders{end+1} = 'VisualMatchedFilter'; end
n = numel(decoders)*numel(cfg.FComplex);
modelDir = fileparts(mfilename('fullpath')); root = fileparts(fileparts(modelDir));
oldPath = path; cleanup = onCleanup(@() path(oldPath)); %#ok<NASGU>
addpath(modelDir,root);
base = buildPhaseV1Encoder(); caches = cell(n,1);
result = struct('config',cfg,'clusters',clusters,'best',{cell(n,1)}, ...
    'baselines',{cell(n,1)},'dense',{cell(n,1)},'sourceProductionFile',productionFile, ...
    'sourceRescueFile',rescueFile,'finalization',settings,'status','selecting converged fits');
empty = struct('Decoder',"",'FComplex',NaN,'SelectedNLL',NaN,'Source',"", ...
    'SourceFile',"",'SourceCheckpoint',"",'RestartStart',NaN,'InitializationSource',"", ...
    'Converged',false,'ExitFlag',NaN,'BaselineConverged',false,'BaselineCheckpoint',"", ...
    'GainBound1',false,'GainBound2',false,'GainBound3',false, ...
    'SigmaRelBound1',false,'SigmaRelBound2',false,'SigmaRelBound3',false, ...
    'OptoBound1',false,'OptoBound2',false,'OptoBound3',false,'NormBound',false, ...
    'AnyBound',false,'OrderingActive',false,'ProductionConvergedNLL',NaN, ...
    'ImprovementVsProduction',NaN,'RescueImprovement',false,'NumericalTie',false);
provenance = repmat(empty,n,1);
audit = repmat(struct('Decoder',"",'FComplex',NaN,'Source',"",'Checkpoint',"", ...
    'NLL',NaN,'Eligible',false,'Reason',""),0,1);
index = 0;
for fraction = cfg.FComplex(:)'
    for d = 1:numel(decoders)
        index = index+1; decoder = decoders{d};
        cache = buildPhaseV1Cache(base,fraction,decoder); caches{index} = cache;
        b = find(cellfun(@(x) strcmp(x.decoder,decoder) && x.fComplex==fraction,production.baselines));
        assert(isscalar(b),'Missing/duplicate production baseline for %s %.2f.',decoder,fraction);
        baseline = production.baselines{b};
        matching = find(cellfun(@(x) isstruct(x) && isfield(x,'decoder') && ...
            isfield(x,'fComplex') && strcmp(x.decoder,decoder) && x.fComplex==fraction,fits));
        good = [];
        for j = matching(:)'
            fit = fits{j}; [valid,reason] = eligible(fit,baseline,cache,cfg,settings.NLLTolerance);
            if valid
                reproduced = score(cache,clusters,fit.parameters);
                valid = all(isfinite(reproduced),'all') && ...
                    max(abs(reproduced-fit.conditionNLL),[],'all')<=settings.NLLTolerance && ...
                    abs(sum(reproduced,'all')-fit.totalNLL)<=settings.NLLTolerance;
                if ~valid, reason = "saved NLL does not reproduce"; end
            end
            a = struct('Decoder',string(decoder),'FComplex',fraction,'Source',sources(j), ...
                'Checkpoint',"",'NLL',NaN,'Eligible',valid,'Reason',reason);
            if isfield(fit,'checkpoint'), a.Checkpoint = string(fit.checkpoint); end
            if isfield(fit,'totalNLL') && isscalar(fit.totalNLL), a.NLL = fit.totalNLL; end
            audit(end+1,1) = a; %#ok<AGROW>
            if valid, good(end+1) = j; end %#ok<AGROW>
        end
        assert(~isempty(good),'phaseV1:NoConvergedFit', ...
            'No valid converged fit for %s %.2f; finalization refuses an unconverged fallback.',decoder,fraction);
        [~,winner] = min(cellfun(@(x) x.totalNLL,fits(good)));
        selectedIndex = good(winner); selected = fits{selectedIndex};
        result.best{index} = selected; result.baselines{index} = baseline;
        q = selected.parameters;
        dense = repmat(struct('x',[],'PC',[],'details',[]),3,1);
        for c = 1:3
            x = linspace(0,max(100,max(clusters(c).data.x)),cfg.DensePoints);
            par = parameters(cache,q,c);
            [pc,details] = predictPhaseV1(cache,x,par);
            dense(c).x = x; dense(c).PC = pc; dense(c).details = details;
        end
        result.dense{index} = dense;
        r = empty; r.Decoder = string(decoder); r.FComplex = fraction;
        r.SelectedNLL = selected.totalNLL; r.Source = sources(selectedIndex);
        if r.Source=="production", r.SourceFile = string(productionFile);
        else, r.SourceFile = string(rescueFile); end
        r.SourceCheckpoint = string(selected.checkpoint); r.RestartStart = selected.restart;
        if isfield(selected,'initializationSource'), r.InitializationSource = string(selected.initializationSource); end
        r.Converged = true; r.ExitFlag = selected.exitflag; r.BaselineConverged = true;
        r.BaselineCheckpoint = string(selected.baselineCheckpoint);
        for c = 1:3
            r.(sprintf('GainBound%d',c)) = logical(selected.boundHits(c));
            r.(sprintf('SigmaRelBound%d',c)) = logical(selected.boundHits(c+3));
            r.(sprintf('OptoBound%d',c)) = logical(selected.boundHits(c+6));
        end
        r.NormBound = logical(selected.boundHits(10)); r.AnyBound = any(selected.boundHits);
        r.OrderingActive = selected.orderingActive;
        fromProduction = good(sources(good)=="production");
        if ~isempty(fromProduction)
            r.ProductionConvergedNLL = min(cellfun(@(x) x.totalNLL,fits(fromProduction)));
            r.ImprovementVsProduction = r.ProductionConvergedNLL-r.SelectedNLL;
            r.NumericalTie = abs(r.ImprovementVsProduction)<=settings.NLLTolerance;
            r.RescueImprovement = r.Source=="rescue" && r.ImprovementVsProduction>settings.NLLTolerance;
        end
        provenance(index) = r;
    end
end
result.provenance = struct2table(provenance); result.candidateAudit = struct2table(audit);
[result.summary,result.comparison] = phaseV1Summary(result);
result.allComplexEquivalence = allComplexCheck(caches,result.best,clusters,settings.NLLTolerance);
outputDir = fullfile(root,'outputs','unifiedV1PhaseFinal', ...
    ['final-' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);
assert(~isfolder(outputDir)); mkdir(outputDir); result.outputDir = outputDir;
result.status = 'selected fits validated; figures pending';
save(fullfile(outputDir,'final-results.mat'),'result','-v7.3');
writetable(result.comparison,fullfile(outputDir,'final-model-comparison.csv'));
writetable(result.summary,fullfile(outputDir,'final-cluster-parameters.csv'));
writetable(result.provenance,fullfile(outputDir,'final-fit-provenance.csv'));
% Rebuild every figure; no stale production predictions or figure paths survive.
result.forwardDiagnosticPaths = plotPhaseV1Forward(base,caches,cfg.PrimaryFComplex,outputDir);
result.figurePaths = plotPhaseV1(result,base,caches);
result.status = 'complete'; save(fullfile(outputDir,'final-results.mat'),'result','-v7.3');
disp(result.provenance); fprintf('Final selected results: %s\n',outputDir);
end

function [valid,reason] = eligible(fit,baseline,cache,cfg,tolerance)
valid = false; reason = "missing fields or obsolete checkpoint";
required = {'status','noiseParameterization','parameters','conditionNLL','totalNLL', ...
    'exitflag','baselineExitflag','baselineParameters','baselineUnit','baselineBounds', ...
    'canonicalVisualDV','sigmaRel','sigmaRaw','SigmaRelBound','boundHits','orderingActive', ...
    'checkpoint','baselineCheckpoint','restart','joint'};
if ~all(isfield(fit,required)) || ~strcmp(fit.noiseParameterization,'sigmaRel-v1'), return; end
reason = "incomplete or unconverged opto/baseline fit";
if ~strcmp(fit.status,'complete') || ~isscalar(fit.exitflag) || ~isfinite(fit.exitflag) || ...
        ~(fit.exitflag>0) || numel(fit.baselineExitflag)~=3 || ...
        ~all(fit.baselineExitflag>0) || ~strcmp(baseline.status,'complete') || ...
        ~all(baseline.baselineExitflag>0)
    return
end
q = fit.parameters;
reason = "invalid parameters, bounds or score";
if ~isequal(size(q),[1 10]) || ~isreal(q) || any(~isfinite(q)) || ...
        ~isscalar(fit.totalNLL) || ~isreal(fit.totalNLL) || ~isfinite(fit.totalNLL) || ...
        ~isequal(size(fit.conditionNLL),[3 3]) || ~isreal(fit.conditionNLL) || ...
        any(~isfinite(fit.conditionNLL),'all') || ...
        ~isequal(size(fit.boundHits),[1 10]) || ~all(ismember(fit.boundHits,[0 1]))
    return
end
p = buildUnifiedV1Params();
lo = [repmat(cfg.VisualGainBounds(1),1,3),repmat(cfg.SigmaRelBounds(1),1,3), ...
    repmat(cfg.GOptoBounds(1),1,3),p.etaNormBounds(1)];
hi = [repmat(cfg.VisualGainBounds(2),1,3),repmat(cfg.SigmaRelBounds(2),1,3), ...
    repmat(cfg.GOptoBounds(2),1,3),p.etaNormBounds(2)];
if any(q<lo-1e-12*max(1,abs(lo))) || any(q>hi+1e-12*max(1,abs(hi))) || any(diff(q(7:9))<0), return; end
reason = "baseline or noise metadata mismatch";
if ~isequal(q(1:6),baseline.parameters) || ~isequal(fit.baselineParameters,baseline.parameters) || ...
        ~isequal(fit.baselineUnit,baseline.baselineUnit) || ~isequal(fit.baselineBounds,baseline.baselineBounds) || ...
        ~isequal(fit.baselineExitflag,baseline.baselineExitflag) || ...
        ~isequal(fit.canonicalVisualDV,cache.canonicalVisualDV) || ...
        ~isequal(baseline.canonicalVisualDV,cache.canonicalVisualDV) || ...
        ~isequal(fit.sigmaRel,q(4:6)) || ~isequal(fit.sigmaRaw,q(4:6)*abs(cache.canonicalVisualDV)) || ...
        ~isequal(fit.SigmaRelBound,fit.boundHits(4:6))
    return
end
if abs(sum(fit.conditionNLL,'all')-fit.totalNLL)>tolerance, reason = "inconsistent NLL total"; return; end
valid = true; reason = "eligible";
end

function par = parameters(cache,q,c)
par = struct('visualGain',q(c),'sigma',q(c+3)*abs(cache.canonicalVisualDV), ...
    'gOpto',q(c+6),'etaNorm',q(10));
end

function nll = score(cache,clusters,q)
nll = zeros(3,3);
for c = 1:3
    pc = predictPhaseV1(cache,clusters(c).data.x,parameters(cache,q,c));
    for condition = 1:3
        nll(c,condition) = unifiedV1Likelihood(pc,clusters(c).data,condition);
    end
end
end

function checks = allComplexCheck(caches,best,clusters,tolerance)
sf = find(cellfun(@(c) c.fComplex==1 && strcmp(c.decoder,'FeatureSF'),caches));
sharp = find(cellfun(@(c) c.fComplex==1 && strcmp(c.decoder,'FeatureSFPhase'),caches));
checks = struct('tested',false,'maxPCDifference',NaN,'maxNLLDifference',NaN);
if isempty(sf) && isempty(sharp), return; end
assert(isscalar(sf) && isscalar(sharp),'Both feature readouts are required at fComplex=1.');
checks.maxPCDifference = 0; checks.maxNLLDifference = 0;
for j = [sf sharp]
    q = best{j}.parameters;
    for c = 1:3
        x = unique([clusters(c).data.x(:)' linspace(0,100,101)]);
        par = parameters(caches{sf},q,c);
        first = predictPhaseV1(caches{sf},x,par);
        second = predictPhaseV1(caches{sharp},x,par);
        assert(all(isfinite(first),'all') && all(isfinite(second),'all'));
        checks.maxPCDifference = max(checks.maxPCDifference,max(abs(first-second),[],'all'));
    end
    a = score(caches{sf},clusters,q); b = score(caches{sharp},clusters,q);
    assert(all(isfinite(a),'all') && all(isfinite(b),'all'));
    checks.maxNLLDifference = max([checks.maxNLLDifference,max(abs(a-b),[],'all'),abs(sum(a-b,'all'))]);
end
assert(isequal(caches{sf}.canonicalVisualDV,caches{sharp}.canonicalVisualDV));
assert(checks.maxPCDifference<=1e-10 && checks.maxNLLDifference<=tolerance, ...
    'All-complex feature predictions/NLL differ for identical parameters.');
checks.tested = true;
end
