function [clusters,provenance] = loadUnifiedV1PowerClusters(modelFile)
% Preserve historical session-level Merged observations before contrast binning.
archive = load(modelFile,'mdlStruct');
m = archive.mdlStruct.LweibullfreeAllC1;
prefix = 'LweibullfreeAllPowerClusterAggregate';
records = archive.mdlStruct.([prefix 'Fit']);
labels = archive.mdlStruct.([prefix 'Labels']);
experimental = archive.mdlStruct.([prefix 'ExperimentalMask']);
control = archive.mdlStruct.([prefix 'ControlMask']);
names = {'baseline','con','incon'};
emptyCluster = struct('clusterID',[],'modelRows',[],'blockIdx',[], ...
    'power',[],'data',[],'display',[],'weibull',[]);
clusters = repmat(emptyCluster,3,1);
for c = 1:3
    selected = arrayfun(@(r) r.clusterID==c && ...
        strcmp(r.columnTargetGroup,'experimental'),records);
    assert(nnz(selected)==1,'Expected one experimental aggregate for cluster %d.',c);
    record = records(selected);
    rows = find(labels(:)==c & experimental(:));
    assert(~isempty(rows) && ~any(control(rows)),'Invalid experimental cluster selection.');
    assert(isequal(rows(:),record.mdlRowIndices(:)), ...
        'Saved aggregate and finalized model-row selection differ.');
    blocks = m.clusterBlocksIdx(rows);
    assert(isequal(blocks(:),record.sourceBlockIndices(:)) && ...
        all(m.powerClusterByBlock(blocks)==c),'Finalized block/cluster mapping differs.');
    assert(record.opts.binWidth==5 && record.opts.minSessionsPerBin==1 && ...
        ~record.opts.useMedianForPlot,'Unexpected historical display convention.');
    power = record.stimulationStats.totalPower;
    assert(all(isfinite([power.min power.median power.max])) && ...
        power.min<=power.median && power.median<=power.max,'Missing canonical power metadata.');
    x = cell(1,3); y = x; source = x;
    for condition = 1:3
        for row = rows(:)'
            xx = reshape(m.xBlock(condition,:,row),1,[]);
            yy = reshape(m.yBlock(condition,:,row),1,[]);
            use = isfinite(xx) & isfinite(yy);
            x{condition} = [x{condition} abs(xx(use))]; %#ok<AGROW>
            y{condition} = [y{condition} yy(use)]; %#ok<AGROW>
            source{condition} = [source{condition} repmat(row,1,nnz(use))]; %#ok<AGROW>
        end
        assert(~isempty(x{condition}) && all(y{condition}>=0 & y{condition}<=100));
    end
    width = max(cellfun(@numel,x));
    data = struct('xByCondition',{x},'y',nan(3,width), ...
        'success',nan(3,width),'total',nan(3,width),'valid',false(3,width), ...
        'modelRow',nan(3,width),'scoreLabel','Merged nominal-count NLL');
    display = struct();
    for condition = 1:3
        xx = x{condition}; yy = y{condition}; use = 1:numel(xx);
        tolerance = sqrt(eps)*max(1,max(xx));
        n = 20*ones(size(xx)); n(xx<=tolerance) = 40;
        k = min(max(round(yy/100.*n),0),n);
        data.y(condition,use) = yy; data.valid(condition,use) = true;
        data.success(condition,use) = k; data.total(condition,use) = n;
        data.modelRow(condition,use) = source{condition};
        display.(names{condition}) = record.merged.(names{condition});
        % Audit against saved display counts; binning never changes fitting data.
        bins = 5*round(xx/5); saved = display.(names{condition});
        assert(isequal(unique(bins),saved.x(:)'), 'Saved display bin centers differ.');
        for b = 1:numel(saved.x)
            assert(sum(k(bins==saved.x(b)))==saved.successes(b) && ...
                sum(n(bins==saved.x(b)))==saved.nTrials(b), ...
                'Native count reconstruction does not reproduce the saved display.');
        end
    end
    % Evaluate identical native contrasts once, retaining each observation's NLL.
    uniqueX = cell(1,3); data.nativeToUnique = cell(1,3);
    for condition = 1:3
        [uniqueX{condition},~,data.nativeToUnique{condition}] = unique(x{condition});
    end
    uniqueWidth = max(cellfun(@numel,uniqueX));
    evaluation = struct('xByCondition',{uniqueX},'y',nan(3,uniqueWidth), ...
        'valid',false(3,uniqueWidth));
    for condition = 1:3, evaluation.valid(condition,1:numel(uniqueX{condition})) = true; end
    data.evaluation = evaluation;
    f = record.merged.fit;
    assert(f.success && isfinite(f.nLL),'Saved aggregate Weibull fit is invalid.');
    prediction = nan(size(data.y));
    for condition = 1:3
        q = f.(names{condition}).params;
        assert(numel(q)==4 && all(isfinite(q)) && q(3)>0 && q(4)>0);
        xx = x{condition};
        prediction(condition,data.valid(condition,:)) = ...
            100*(q(2)+(1-exp(-(xx/q(3)).^q(4)))*(1-q(1)-q(2)));
    end
    nll = zeros(1,3);
    for condition = 1:3
        nll(condition) = unifiedV1Likelihood(prediction,data,condition);
    end
    clusters(c).clusterID = c; clusters(c).modelRows = rows(:)';
    clusters(c).blockIdx = blocks(:)'; clusters(c).power = power;
    clusters(c).data = data; clusters(c).display = display;
    clusters(c).weibull = struct('fit',f,'prediction',prediction, ...
        'conditionNLL',nll,'nativeRescoredNLL',sum(nll),'legacyBinnedNLL',f.nLL, ...
        'label','saved Weibull rescored on native Merged contrasts');
    fprintf('Cluster %d: blocks %s; Ptotal median %.6g mW, range %.6g--%.6g mW.\n', ...
        c,mat2str(blocks(:)'),power.median,power.min,power.max);
end
low = arrayfun(@(c) c.power.min,clusters);
high = arrayfun(@(c) c.power.max,clusters);
medianPower = arrayfun(@(c) c.power.median,clusters);
ordered = all(diff(medianPower)>0) && all(high(1:2)<=low(2:3));
provenance = struct('modelFile',modelFile,'sourceField','LweibullfreeAllC1.xBlock/yBlock', ...
    'aggregateField',[prefix 'Fit'],'clusterIDs',1:3,'targetGroup','experimental', ...
    'scoreLabel','Merged nominal-count NLL','measuredTrialCounts',false, ...
    'nativeContrasts',true,'historicalMergedAveragingPreserved',true, ...
    'orderedDeliveredPower',ordered,'powerUnits','mW', ...
    'countRule','n=20; n=40 at existing zero tolerance; k=clip(round(y*n/100),0,n)', ...
    'probabilityClip',[1e-10 1-1e-10]);
clear archive m records
fprintf('Verified increasing non-overlapping delivered-power bands: %d.\n',ordered);
end
