function result = runBillOneBlock(options, inputData)
%RUNBILLONEBLOCK Standalone Bill sensitivity and multistart experiment.
% r = runBillOneBlock(struct('Stage','sensitivity'));
% r = runBillOneBlock(struct('BlockIdx',17,'Stage','fit'));
% BlockIdx indexes analysisBlockID, NOT the row within a power cluster.
% Uses saved merged observations and nominal 20/40 counts for development.
% Does not run Psycluster, change its configuration, or write to animal data.
if nargin == 0, options = struct(); end
root = fileparts(mfilename('fullpath'));
defaults = struct('Animal','Chip','Chamber','L','PowerCluster',2, ...
    'BlockIdx',[], 'Stage','sensitivity', 'OutputDir','', ...
    'ModelFile','Y:\Chip\Meta\psychometrics\L-chamber\weibullfreeAll\mdlStructL20.mat', ...
    'SummaryFile','Y:\Chip\Meta\summary\statisticsL-final43.mat', ...
    'CrossTalkCaps',[], 'ProfileNames',{{}}, 'ProfilePoints',7, ...
    'nStarts',80,'nKeep',8,'cheapTrials',512,'finalTrials',8192, ...
    'maxEvaluations',1500,'startSeed',417,'simSeed',71, ...
    'finalSeeds',[171 271 371], 'SweepPoints',9);
names = fieldnames(options);
for i = 1:numel(names)
    assert(isfield(defaults,names{i}), 'Unknown option: %s',names{i});
    defaults.(names{i}) = options.(names{i});
end
cfg = defaults;
assert(any(strcmp(cfg.Stage,{'sensitivity','fit','prepare','production'})), ...
    'Stage must be sensitivity, fit, prepare, or production.');
assert(all(cfg.CrossTalkCaps > 0 & cfg.CrossTalkCaps <= 0.25), 'Invalid cross-talk caps.');
if ~strcmp(cfg.Animal,'Chip') || ~strcmp(cfg.Chamber,'L')
    assert(isfield(options,'ModelFile') && isfield(options,'SummaryFile'), ...
        'Specify matching ModelFile and SummaryFile for another animal/chamber.');
end
% Bind inspected implementations explicitly; restore the caller's path/cwd.
oldPath = path; oldDir = pwd;
environmentCleanup = onCleanup(@() restoreEnvironment(oldPath,oldDir)); %#ok<NASGU>
simDir = fullfile(root,'psychometrics','bayesModel');
weibDir = fullfile(root,'psychometrics','weibullModel');
addpath(fullfile(root,'utils'),weibDir,simDir);
cd(simDir);
simulator = @columnarBayesMdlGPT52;
simInfo = functions(simulator);
assert(strcmpi(simInfo.file,fullfile(simDir,'columnarBayesMdlGPT52.m')), ...
    'Unexpected Bill resolution. Run clear functions in your MATLAB session.');
cd(weibDir);
weibull = @weibullMdl;
weibInfo = functions(weibull);
assert(strcmpi(weibInfo.file,fullfile(weibDir,'weibullMdl.m')), 'Unexpected Weibull resolution.');
cd(root);
fprintf('Bill simulator: %s\nWeibull: %s\n',simInfo.file,weibInfo.file);
if nargin < 2
    source = load(cfg.ModelFile,'mdlStruct');
    context = load(cfg.SummaryFile,'bitmapData','analysisBlockID','datastruct');
else
    source = inputData.source;
    context = inputData.context;
end
field = [cfg.Chamber 'weibullfreeAllC1'];
assert(isfield(source.mdlStruct,field), 'Missing canonical saved model field %s.',field);
m = source.mdlStruct.(field);
assert(isfield(m,'powerCluster') && isfield(m,'powerClusterByBlock'), ...
    'Saved model lacks finalized power-cluster assignments.');
[experimental,~] = classifyOptostimColumnTargets(context.bitmapData.orts,numel(context.analysisBlockID));
blocks = m.clusterBlocksIdx(:);
assert(numel(blocks) == size(m.fittedParams,1), 'Saved block/model row mismatch.');
assert(isequaln(m.powerCluster(:),reshape(m.powerClusterByBlock(blocks),[],1)), ...
    'Row and block power-cluster mappings disagree.');
assert(isequal(m.powerClusterExperimentID(:),reshape(context.analysisBlockID(blocks),[],1)), ...
    'Model and summary experiment mappings disagree.');
if isempty(cfg.BlockIdx)
    rows = find(m.powerCluster(:) == cfg.PowerCluster & experimental(blocks));
else
    rows = find(blocks == cfg.BlockIdx);
    assert(isscalar(rows),'BillSelection:MissingModelRow', ...
        'Chamber row %d is absent from saved Weibull clusterBlocksIdx.',cfg.BlockIdx);
    assert(experimental(cfg.BlockIdx),'BillSelection:UnsupportedTarget', ...
        'Chamber row %d does not use the supported 0/90 target pair.',cfg.BlockIdx);
end
dataCells = cell(numel(rows),1); keep = false(size(rows));
for i = 1:numel(rows)
    [dataCells{i},keep(i),reason] = billSavedData(m,rows(i));
    if ~isempty(cfg.BlockIdx)
        assert(keep(i),'BillSelection:UnusableBehavior','%s',reason);
    end
end
rows = rows(keep); dataCells = dataCells(keep);
assert(~isempty(rows), 'No complete Bill-compatible experimental rows in this power cluster.');
% Compare per-block summaries computed on each block's native observations.
if isempty(cfg.BlockIdx)
    meanObserved = cellfun(@(d) mean(d.y(d.valid)),dataCells);
    distance = abs(meanObserved-median(meanObserved));
    [~,chosen] = min(distance);
    selectionMethod = 'Nearest median per-block mean observed percent correct';
else
    chosen = find(blocks(rows) == cfg.BlockIdx);
    assert(isscalar(chosen), 'Requested BlockIdx is absent or not Bill-compatible in this cluster.');
    selectionMethod = 'Explicit analysisBlockID index';
end
row = rows(chosen); data = dataCells{chosen};
blockIdx = blocks(row); experimentID = context.analysisBlockID(blockIdx);
clusterRows = find(m.powerCluster(:) == m.powerCluster(row));
clusterRelativeIdx = find(clusterRows == row);
expt = context.datastruct(experimentID);
label = sprintf('%s-%s %sR%s | block %d | power cluster %g', ...
    cfg.Animal,cfg.Chamber,string(expt.date),string(expt.run),blockIdx,m.powerCluster(row));
fprintf('Selected %s\nSelection: %s\n',label,selectionMethod);
fprintf('Cluster-relative index: %d | analysisBlockID index: %d | session ID: %d\n', ...
    clusterRelativeIdx,blockIdx,experimentID);
fprintf('Baseline contrasts: %s\n',mat2str(data.xByCondition{1}));
fprintf('Congruent contrasts: %s\n',mat2str(data.xByCondition{2}));
fprintf('Incongruent contrasts: %s\n',mat2str(data.xByCondition{3}));
parameterNames = {'a','b','l','w','g0','n','rmx','e','o'};
reference = [0.066 0.024 0 0 30 2 3 0.5 40];
lb = [0 0 0 0 10 1 0.5 0.2 0];
ub = [0.25 0.25 0.25 0.25 100 4 10 0.8 80];
% rmx is in unit-Gaussian-noise units in BOTH original and accelerated code.
% Its larger historical fitting bounds are not a response-unit conversion.
result = struct('config',cfg,'label',label,'blockIdx',blockIdx, ...
    'experimentID',experimentID,'modelRow',row,'selectionMethod',selectionMethod, ...
    'parameterNames',{parameterNames},'reference',reference,'lb',lb,'ub',ub, ...
    'data',data,'simulatorFile',simInfo.file,'weibullFile',weibInfo.file);
result.nominalCountsOnly = true;
invalid = struct('parameters',{},'trialsPerLevel',{},'seed',{},'reason',{});
result.weibull.parameters = reshape(m.fittedParams(row,1:12,1),1,[]);
result.weibull.predictions = nan(size(data.y));
predictionFields = {'pcntrl','pc','pic'};
for c = 1:3
    wp = weibull(data.xByCondition{c},result.weibull.parameters);
    result.weibull.predictions(c,data.valid(c,:)) = wp.(predictionFields{c});
end
result.weibull.NLL = nominalNLL(result.weibull.predictions,data);
% A descriptive-reference failure is not a Bill data exclusion.
if isempty(cfg.OutputDir)
    result.outputDir = fullfile(root,'outputs','bill-one-block', ...
        [char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')) '_block' num2str(blockIdx)]);
else
    result.outputDir = cfg.OutputDir;
end
if strcmp(cfg.Stage,'prepare'), return; end
mkdir(result.outputDir);
if ~strcmp(cfg.Stage,'production')
% Predictions stay on the measured decoder grid. Dense x changes the decoder.
result.sensitivity = struct([]);
fig = figure('Name',['Bill sensitivity | ' label],'Position',[40 40 1450 1050]);
tiledlayout(9,4,'TileSpacing','compact');
conditionNames = {'Baseline','Congruent','Incongruent'};
for j = 1:9
    values = unique([linspace(lb(j),ub(j),cfg.SweepPoints) reference(j)]);
    predictions = nan(3,size(data.y,2),numel(values)); nll = inf(size(values));
    for k = 1:numel(values)
        p = reference; p(j) = values(k);
        [nll(k),predictions(:,:,k)] = evaluate(p,cfg.finalTrials,cfg.simSeed);
    end
    result.sensitivity(j).name = parameterNames{j};
    result.sensitivity(j).values = values;
    result.sensitivity(j).predictions = predictions;
    result.sensitivity(j).NLL = nll;
    colors = parula(numel(values));
    for c = 1:3
        ax = nexttile; hold(ax,'on');
        for k = 1:numel(values)
            plot(ax,data.xByCondition{c},predictions(c,data.valid(c,:),k),'Color',colors(k,:));
        end
        plot(ax,data.xByCondition{c},data.y(c,data.valid(c,:)),'ko','MarkerSize',3);
        ylim(ax,[0 100]); title(ax,[parameterNames{j} ' | ' conditionNames{c}]);
        if numel(values)>1, clim(ax,[values(1) values(end)]); end
        colormap(ax,colors); colorbar(ax);
    end
    nexttile; plot(values,nll,'k.-'); title([parameterNames{j} ' | nominal NLL']);
    drawnow;
end
sgtitle([label ' | one-at-a-time, historical reference; color = parameter value']);
exportgraphics(fig,fullfile(result.outputDir,'sensitivity.png'),'Resolution',140);
% Explicit scale check includes old large rmx values without forcing their bounds.
scaleValues = [0.5 1 2 3 5 10 30 70 100 200 600];
for i = 1:numel(scaleValues)
    p = reference; p(7) = scaleValues(i);
    [result.rmxScale.NLL(i),result.rmxScale.predictions(:,:,i)] = evaluate(p,cfg.finalTrials,cfg.simSeed);
end
result.rmxScale.values = scaleValues;
scaleFig = figure('Name','Bill response scale'); tiledlayout(1,4);
for c = 1:3
    nexttile; plot(data.xByCondition{c},squeeze(result.rmxScale.predictions(c,data.valid(c,:),:)));
    ylim([0 100]); title(conditionNames{c}); xlabel('Measured contrast');
end
nexttile; semilogx(scaleValues,result.rmxScale.NLL,'o-'); xlabel('rmx'); ylabel('Nominal NLL');
legend(string(scaleValues),'Location','best');
exportgraphics(scaleFig,fullfile(result.outputDir,'rmx-scale.png'),'Resolution',140);
checkpoint();
if strcmp(cfg.Stage,'sensitivity')
    fprintf('Sensitivity saved: %s\nUse Stage=fit with BlockIdx=%d to fit this same block.\n',result.outputDir,blockIdx);
    return
end
end % Optional one-block sensitivity and scale diagnostics.
% Caps are explicit follow-up hypotheses selected after inspecting sensitivity.
caps = unique([0.25 reshape(cfg.CrossTalkCaps,1,[])],'stable');
for v = 1:numel(caps)
    upper = ub; upper(1:4) = caps(v);
    fprintf('Cross-talk upper bound %.4g\n',caps(v));
    fitted = fitBillOneBlockStarts(@evaluate,reference,lb,upper,cfg);
    fitted.crossTalkCap = caps(v);
    save(fullfile(result.outputDir,sprintf('fit-cap-%g.mat',caps(v))), ...
        'fitted','-v7.3');
    if v == 1
        result.variants = fitted;
    else
        result.variants(end+1) = fitted;
    end
    checkpoint();
    if strcmp(cfg.Stage,'production'), return; end
    solutions = fitted.solutions;
    params = vertcat(solutions.parameters);
    summary = array2table(params,'VariableNames',parameterNames);
    summary.NLL = [solutions.NLL]'; summary.NLLSeedSD = [solutions.NLLSeedSD]';
    summary.ExitFlag = [solutions.exitflag]'; summary.BoundHit = [solutions.boundHit]';
    writetable(summary,fullfile(result.outputDir,sprintf('finalists-cap-%g.csv',caps(v))));
    disp(summary);
    best = solutions(1);
    diagnostic = figure('Name',['Bill fit | ' label]); tiledlayout(2,3);
    for c = 1:3
        x = data.xByCondition{c}; use = data.valid(c,:);
        nexttile; plot(x,data.y(c,use),'ko',x,best.predictions(c,use),'-r', ...
            x,result.weibull.predictions(c,use),'--b');
        ylim([0 100]); title(conditionNames{c}); xlabel('Contrast'); ylabel('Correct (%)');
        if c == 1, legend('Observed','Bill','Saved Weibull','Location','best'); end
    end
    for c = 1:3
        x = data.xByCondition{c}; use = data.valid(c,:);
        nexttile; plot(x,data.y(c,use)-best.predictions(c,use),'r-o', ...
            x,data.y(c,use)-result.weibull.predictions(c,use),'b--');
        yline(0,':k'); xlabel('Contrast'); ylabel('Observed - predicted (pp)');
    end
    sgtitle(sprintf('%s | cap %.3g | Bill mean NLL %.3f (seed SD %.3f), Weibull %.3f', ...
        label,caps(v),best.NLL,best.NLLSeedSD,result.weibull.NLL));
    exportgraphics(diagnostic,fullfile(result.outputDir,sprintf('fit-cap-%g.png',caps(v))),'Resolution',160);
    convergence = figure('Name','Bill finalist parameter stability'); tiledlayout(3,3);
    for j = 1:9
        nexttile; plot(params(:,j),'o-'); yline(lb(j),':'); yline(upper(j),':');
        title(parameterNames{j}); xlabel('Finalist rank by high-budget NLL');
    end
    exportgraphics(convergence,fullfile(result.outputDir,sprintf('parameters-cap-%g.png',caps(v))),'Resolution',140);
    checkpoint();
end
% Only explicitly selected parameters are profiled; all others reoptimized.
result.profiles = struct([]);
for j = 1:numel(cfg.ProfileNames)
    index = find(strcmp(parameterNames,cfg.ProfileNames{j}));
    assert(isscalar(index), 'Unknown profile parameter.');
    best = result.variants(1).solutions(1).parameters;
    values = unique([linspace(lb(index),ub(index),cfg.ProfilePoints) best(index)]);
    profile = struct('name',parameterNames{index},'values',values,'fits',{{}},'NLL',[]);
    for k = 1:numel(values)
        lower = lb; upper = ub; lower(index) = values(k); upper(index) = values(k);
        profile.fits{k} = fitBillOneBlockStarts(@evaluate,best,lower,upper,cfg);
        profile.NLL(k) = profile.fits{k}.solutions(1).NLL;
    end
    result.profiles(j) = profile;
    f = figure('Name',['Profile ' profile.name]);
    plot(values,profile.NLL-min(profile.NLL),'o-'); xlabel(profile.name); ylabel('Profile delta NLL');
    exportgraphics(f,fullfile(result.outputDir,['profile-' profile.name '.png']),'Resolution',140);
    checkpoint();
end
fprintf('Results saved: %s\n',result.outputDir);

    function [nll,prediction] = evaluate(p,nTrials,seed)
        % Keep objective RNG resets from changing optimizer randomness.
        previousRNG = rng; rngCleanup = onCleanup(@() rng(previousRNG)); %#ok<NASGU>
        opts = struct('useGPU',false,'seed',seed,'balanceTrialTypes',true, ...
            'nTrialsPerLevel',repmat(nTrials,numel(data.x),1));
        prediction = nan(size(data.y));
        if any(~isfinite(p)) || ~isreal(p)
            nll = Inf; recordInvalid(p,nTrials,seed,'Invalid parameter vector'); return
        end
        % Separate baseline ensures parameter-dependent opto tie draws cannot
        % alter baseline RNG consumption when only opto parameters change.
        baselineP = p; baselineP(9) = 0;
        if isequal(data.xByCondition{1},data.xByCondition{2},data.xByCondition{3})
            % Preserve the validated common-grid calls exactly.
            base = simulator(data.x,baselineP,opts);
            stim = simulator(data.x,p,opts);
            prediction = [base.pcntrl;stim.pc;stim.pic];
        else
            predictionFields = {'pcntrl','pc','pic'};
            for condition = 1:3
                x = data.xByCondition{condition};
                opts.nTrialsPerLevel = repmat(nTrials,numel(x),1);
                parameters = p;
                if condition == 1, parameters = baselineP; end
                response = simulator(x,parameters,opts);
                prediction(condition,data.valid(condition,:)) = response.(predictionFields{condition});
            end
        end
        nll = nominalNLL(prediction,data);
        if ~isfinite(nll)
            recordInvalid(p,nTrials,seed,'Nonfinite, complex, or out-of-range prediction');
        end
    end

    function recordInvalid(p,nTrials,seed,reason)
        invalid(end+1) = struct('parameters',p,'trialsPerLevel',nTrials,'seed',seed,'reason',reason);
    end

    function checkpoint()
        result.invalidEvaluations = invalid;
        save(fullfile(result.outputDir,'results.mat'),'result','-v7.3');
    end
end

function value = nominalNLL(prediction,data)
value = Inf;
prediction = prediction(data.valid);
if ~isreal(prediction) || any(~isfinite(prediction)) || ...
        any(prediction<0 | prediction>100), return; end
p = min(max(prediction/100,1e-10),1-1e-10);
success = data.success(data.valid); total = data.total(data.valid);
value = -sum(success.*log(p)+(total-success).*log1p(-p));
end

function restoreEnvironment(oldPath,oldDir)
path(oldPath); cd(oldDir);
end
