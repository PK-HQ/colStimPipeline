function [sessions,provenance] = loadUnifiedV1Sessions(cfg)
% Prepare requested observations from canonical Psycluster inputs.
% Bill is a scalar CSV benchmark only; no Bill MAT files are opened.
blocks = cfg.BlockIdx;
validateattributes(blocks,{'numeric'},{'vector','integer','positive'});
assert(numel(unique(blocks))==numel(blocks),'Duplicate requested blocks.');
[~,~,extension] = fileparts(cfg.BenchmarkCSV);
assert(strcmpi(extension,'.csv'),'BenchmarkCSV must be the lightweight CSV.');
opts = detectImportOptions(cfg.BenchmarkCSV,'VariableNamingRule','preserve');
required = {'Monkey','Chamber','BlockIdx','SessionID','SessionLabel', ...
    'PowerCluster','Status','NLL','WeibullNLL','NominalN'};
assert(all(ismember(required,opts.VariableNames)),'Missing production CSV columns.');
opts.SelectedVariableNames = {'BlockIdx'};
index = readtable(cfg.BenchmarkCSV,opts);
assert(numel(unique(index.BlockIdx))==height(index),'Duplicate benchmark block IDs.');
[found,rows] = ismember(blocks,index.BlockIdx);
assert(all(found),'Requested block is absent from the benchmark CSV.');
% This production CSV has one header row. Read only requested data rows/columns.
opts.SelectedVariableNames = required;
lines = sort(rows(:))+1; opts.DataLines = [lines lines];
benchmark = readtable(cfg.BenchmarkCSV,opts);
assert(height(benchmark)==numel(blocks),'Unexpected CSV row selection.');
% Load canonical preparation inputs once; never load behavioral or Bill states.
fprintf('Preparing requested Psycluster blocks %s (no Bill MAT load).\n',mat2str(blocks));
inputData.source = load(cfg.ModelFile,'mdlStruct');
inputData.context = load(cfg.SummaryFile,'bitmapData','analysisBlockID','datastruct');
info = whos('inputData');
fprintf('Selected preparation variables: %.2f MiB; released after preparation.\n',info.bytes/2^20);
sessions = repmat(struct('blockIdx',[],'sessionID',[],'sessionLabel',[], ...
    'powerCluster',[],'modelRow',[],'data',[],'BillNLL',[],'WeibullNLL',[]), ...
    numel(blocks),1);
for i = 1:numel(blocks)
    b = benchmark(benchmark.BlockIdx==blocks(i),:);
    assert(height(b)==1 && strcmp(string(b.Monkey),'Chip') && ...
        strcmp(string(b.Chamber),'L') && strcmp(string(b.Status),'completed'), ...
        'Requested benchmark is not a completed Chip-L row.');
    prepared = runBillOneBlock(struct('Animal','Chip','Chamber','L', ...
        'BlockIdx',blocks(i),'Stage','prepare','ModelFile',cfg.ModelFile, ...
        'SummaryFile',cfg.SummaryFile),inputData);
    session = inputData.context.datastruct(prepared.experimentID);
    label = sprintf('%sR%s',string(session.date),string(session.run));
    m = inputData.source.mdlStruct.LweibullfreeAllC1;
    cluster = m.powerClusterByBlock(blocks(i));
    assert(prepared.blockIdx==blocks(i) && prepared.experimentID==b.SessionID && ...
        strcmp(label,string(b.SessionLabel)) && isequaln(cluster,b.PowerCluster), ...
        'Canonical preparation and benchmark session/cluster mapping disagree.');
    d = prepared.data;
    for c = 1:3
        x = d.xByCondition{c}; use = d.valid(c,:);
        expected = 20*ones(size(x)); expected(x==0) = 40;
        assert(numel(x)==nnz(use) && isequal(d.total(c,use),expected),'Nominal counts/grid mismatch.');
        assert(all(isfinite(x)) && all(x>=0 & x<=100),'Invalid contrast grid.');
    end
    assert(isequaln(d.success,d.y/100.*d.total),'Prepared success counts mismatch.');
    assert(sum(d.total(d.valid))==b.NominalN,'Prepared count total differs from benchmark.');
    assert(isfinite(b.NLL) && isfinite(b.WeibullNLL),'Invalid benchmark NLL.');
    assert(abs(prepared.weibull.NLL-b.WeibullNLL)<1e-6, ...
        'Current prepared Weibull NLL differs from the production benchmark.');
    sessions(i).blockIdx = prepared.blockIdx;
    sessions(i).sessionID = prepared.experimentID;
    sessions(i).sessionLabel = label;
    sessions(i).powerCluster = cluster;
    sessions(i).modelRow = prepared.modelRow;
    sessions(i).data = d;
    sessions(i).BillNLL = b.NLL;
    sessions(i).WeibullNLL = b.WeibullNLL;
    clear prepared session m d
end
% Retain shared preparation inputs only until the last requested record is copied.
clear inputData
provenance = struct('benchmarkCSV',cfg.BenchmarkCSV,'modelFile',cfg.ModelFile, ...
    'summaryFile',cfg.SummaryFile,'requestedBlockIdx',blocks, ...
    'sessionIDs',[sessions.sessionID], ...
    'preparation','runBillOneBlock Stage=prepare -> billSavedData', ...
    'nominalCountsOnly',true,'benchmarkColumns',{required}, ...
    'preparationInputMiB',info.bytes/2^20);
end
