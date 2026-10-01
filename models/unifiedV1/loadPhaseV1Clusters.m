function [clusters,meta] = loadPhaseV1Clusters(cfg)
% Read exact saved 5%-contrast Merged counts; never refit the Weibull.
archive = load(cfg.ModelFile,'mdlStruct','bitmapData','behavioralData');
m = archive.mdlStruct; prefix = 'LweibullfreeAllPowerClusterAggregate';
records = m.([prefix 'Fit']); source = m.LweibullfreeAllC1;
labels = m.([prefix 'Labels']); experimental = m.([prefix 'ExperimentalMask']);
control = m.([prefix 'ControlMask']); names = {'baseline','con','incon'};
empty = struct('clusterID',[],'blocks',[],'modelRows',[],'data',[], ...
    'weibull',[],'metadata',[],'perBlock',[],'visualMetadata',[]);
clusters = repmat(empty,3,1);
for c = 1:3
    use = arrayfun(@(r) r.clusterID==c && strcmp(r.columnTargetGroup,'experimental'),records);
    assert(nnz(use)==1,'Missing/duplicate experimental power cluster.');
    r = records(use); rows = find(labels(:)==c & experimental(:));
    assert(~any(control(rows)) && isequal(rows(:),r.mdlRowIndices(:)));
    blocks = source.clusterBlocksIdx(rows);
    assert(isequal(blocks(:),r.sourceBlockIndices(:)) && all(source.powerClusterByBlock(blocks)==c));
    assert(r.opts.binWidth==5,'Expected historical 5%%-contrast bins.');
    x = unique([r.merged.baseline.x r.merged.con.x r.merged.incon.x]);
    data = struct('x',x,'y',nan(3,numel(x)),'success',nan(3,numel(x)), ...
        'total',nan(3,numel(x)),'valid',false(3,numel(x)));
    prediction = nan(size(data.y)); conditionNLL = zeros(1,3);
    for k = 1:3
        a = r.merged.(names{k}); [found,index] = ismember(a.x,x);
        assert(all(found) && numel(unique(a.x))==numel(a.x));
        assert(all(isfinite(a.successes)) && all(isfinite(a.nTrials)) && ...
            all(a.nTrials>0) && all(a.successes>=0 & a.successes<=a.nTrials));
        data.success(k,index) = a.successes; data.total(k,index) = a.nTrials;
        data.y(k,index) = 100*a.successes./a.nTrials; data.valid(k,index) = true;
        q = r.merged.fit.(names{k}).params;
        prediction(k,index) = 100*(q(2)+(1-exp(-(a.x/q(3)).^q(4)))*(1-q(1)-q(2)));
        conditionNLL(k) = unifiedV1Likelihood(prediction,data,k);
    end
    stored = r.merged.fit.nLL; reproduced = sum(conditionNLL);
    assert(r.merged.fit.success && isfinite(stored) && ...
        abs(reproduced-stored)<=1e-8*max(1,abs(stored)), ...
        'phaseV1:WeibullMismatch','Saved Weibull NLL does not reproduce on the historical counts.');
    columns = nan(numel(blocks),1); power = columns; powerSource = strings(numel(blocks),1);
    geometry = cell(numel(blocks),1);
    for b = 1:numel(blocks)
        metrics = computePowerMetricsFromSource(archive.bitmapData,blocks(b));
        columns(b) = metrics.summary.columns; power(b) = metrics.summary.totalPowerRecomputed;
        powerSource(b) = "canonical PDDMD*AreaON*tDC";
        if ~isfinite(power(b))
            power(b) = metrics.summary.totalPowerStored;
            powerSource(b) = "stored Ptotal fallback used by Psycluster";
            warning('phaseV1:StoredPower','Block %d uses the existing stored-Ptotal fallback.',blocks(b));
        end
        assert(isfinite(columns(b)) && columns(b)>0 && isfinite(power(b)) && power(b)>=0);
        if isfield(archive.behavioralData,'visualStim') && numel(archive.behavioralData.visualStim)>=blocks(b)
            geometry{b} = archive.behavioralData.visualStim(blocks(b));
        end
    end
    metaRow = struct('columns',summaryStats(columns),'Ptotal',summaryStats(power), ...
        'PtotalPerColumn',summaryStats(power./columns));
    clusters(c).clusterID = c; clusters(c).blocks = blocks(:)';
    clusters(c).modelRows = rows(:)'; clusters(c).data = data;
    clusters(c).weibull = struct('fit',r.merged.fit,'prediction',prediction, ...
        'conditionNLL',conditionNLL,'NLL',stored,'reproducedNLL',reproduced);
    clusters(c).metadata = metaRow;
    clusters(c).perBlock = table(blocks(:),columns,power,power./columns,powerSource, ...
        'VariableNames',{'BlockIdx','Columns','Ptotal_mW','PtotalPerColumn_mW','PowerSource'});
    clusters(c).visualMetadata = geometry;
    fprintf('Cluster %d: Weibull stored %.12g, reproduced %.12g, discrepancy %.3g.\n',c,stored,reproduced,reproduced-stored);
    fprintf('  columns %.5g +/- %.5g [%g,%g]; Ptotal %.5g +/- %.5g [%g,%g] mW; per column %.5g +/- %.5g [%g,%g] mW.\n', ...
        metaRow.columns.mean,metaRow.columns.SD,metaRow.columns.min,metaRow.columns.max, ...
        metaRow.Ptotal.mean,metaRow.Ptotal.SD,metaRow.Ptotal.min,metaRow.Ptotal.max, ...
        metaRow.PtotalPerColumn.mean,metaRow.PtotalPerColumn.SD,metaRow.PtotalPerColumn.min,metaRow.PtotalPerColumn.max);
end
low = arrayfun(@(c) c.metadata.Ptotal.min,clusters);
high = arrayfun(@(c) c.metadata.Ptotal.max,clusters);
assert(all(high(1:2)<low(2:3)),'phaseV1:PowerOrder','Measured experimental power bands are not strictly ordered and disjoint.');
meta = struct('file',cfg.ModelFile,'aggregateField',[prefix 'Fit'], ...
    'target','historical 5%-contrast-binned Merged nominal-count binomial NLL', ...
    'measuredRawTrialCounts',false,'probabilityClip',[1e-10 1-1e-10], ...
    'orderedPowerVerified',true,'simulatedColumns',20, ...
    'geometryConvention','canonical centered Gabor; absolute retinal metadata have no calibrated cortical-grid registration', ...
    'visualRanges',visualRanges(clusters));
if cfg.NativeRobustness
    [meta.nativeClusters,meta.nativeProvenance] = loadUnifiedV1PowerClusters(cfg.ModelFile);
end
clear archive m source records
end

function s = summaryStats(x)
assert(all(isfinite(x(:))) && ~isempty(x));
s = struct('mean',mean(x),'SD',std(x),'min',min(x),'max',max(x),'nBlocks',numel(x));
end

function out = visualRanges(clusters)
out = struct();
for name = {'gaborSize','gaborSF','gaborPhs'}
    values = [];
    for c = 1:3
        for b = 1:numel(clusters(c).visualMetadata)
            item = clusters(c).visualMetadata{b};
            if isstruct(item) && isfield(item,name{1})
                v = item.(name{1});
                if isnumeric(v), values = [values;v(:)]; end %#ok<AGROW>
            end
        end
    end
    finite = values(isfinite(values));
    if isempty(finite)
        out.(name{1}) = struct('available',false,'range',[NaN NaN]);
        warning('phaseV1:VisualMetadata','%s is unavailable in saved visual metadata.',name{1});
    else
        out.(name{1}) = struct('available',true,'range',[min(finite) max(finite)]);
        fprintf('Experimental %s range: %s (metadata only).\n',name{1},mat2str(out.(name{1}).range));
    end
end
positions = [];
for c = 1:3
    for b = 1:numel(clusters(c).visualMetadata)
        item = clusters(c).visualMetadata{b};
        if isstruct(item) && isfield(item,'gaborPos') && isnumeric(item.gaborPos) && numel(item.gaborPos)==2
            positions(end+1,:) = reshape(item.gaborPos,1,2); %#ok<AGROW>
        end
    end
end
out.gaborPos = struct('available',false,'xRange',[NaN NaN],'yRange',[NaN NaN]);
positions = positions(all(isfinite(positions),2),:);
if ~isempty(positions)
    out.gaborPos.available = true;
    out.gaborPos.xRange = [min(positions(:,1)) max(positions(:,1))];
    out.gaborPos.yRange = [min(positions(:,2)) max(positions(:,2))];
    fprintf('Experimental position range: x %s, y %s deg (absolute metadata, not registered to cortical grid).\n', ...
        mat2str(out.gaborPos.xRange),mat2str(out.gaborPos.yRange));
else
    warning('phaseV1:VisualMetadata','Finite paired experimental Gabor positions are unavailable.');
end
end
