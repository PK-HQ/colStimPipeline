function result = runUnifiedV1Chamber(options)
% MVP default: Chip-L blocks 5 and 38 only; writes a fresh dedicated directory.
if nargin==0, options = struct(); end
modelDir = fileparts(mfilename('fullpath')); root = fileparts(fileparts(modelDir));
dataRoot = unifiedV1DataRoot();
if isfield(options,'DataRoot'), dataRoot = options.DataRoot; end
cfg = struct('DataRoot',dataRoot,'BlockIdx',[5 38],'BenchmarkCSV',fullfile(root,'outputs','bill','Chip','L', ...
    'production-80x8-v1','chamber-summary.csv'), ...
    'ModelFile',fullfile(dataRoot,'Chip','Meta','psychometrics','L-chamber','weibullfreeAll','mdlStructL20.mat'), ...
    'SummaryFile',fullfile(dataRoot,'Chip','Meta','summary','statisticsL-full43.mat'), ...
    'SaveFullPopulation',false,'NStarts',3,'MaxEvaluations',91, ...
    'MeshTolerance',0.01,'Seed',417,'FitStride',4,'MakePlots',true, ...
    'OptoByBlock',{{}});
fields = fieldnames(options);
for i = 1:numel(fields)
    assert(isfield(cfg,fields{i}),'Unknown option: %s',fields{i});
    cfg.(fields{i}) = options.(fields{i});
end
validateattributes(cfg.NStarts,{'numeric'},{'scalar','integer','positive'});
validateattributes(cfg.FitStride,{'numeric'},{'scalar','integer','positive'});
validateattributes(cfg.SaveFullPopulation,{'logical'},{'scalar'});
assert(~isempty(cfg.BlockIdx),'Specify the blocks explicitly; empty never runs a chamber.');
oldPath = path; cleanup = onCleanup(@() path(oldPath)); %#ok<NASGU>
addpath(root,modelDir);
[sessions,provenance] = loadUnifiedV1Sessions(cfg);
p = buildUnifiedV1Params();
outputDir = fullfile(root,'outputs','unifiedV1', ...
    ['Chip-L-' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);
assert(~isfolder(outputDir),'Output directory exists.'); mkdir(outputDir);
fprintf('Unified output: %s\nBuilding the 101x101 encoder...\n',outputDir);
result = struct('config',cfg,'provenance',provenance,'params',p,'outputDir',outputDir, ...
    'status','building encoder');
encoder = buildUnifiedV1Encoder(p);
result.decoderTraining = encoder.decoders.training;
n = numel(sessions); data = cell(1,n); fullCaches = cell(1,n); cheapCaches = cell(1,n);
calibration = cell(1,n); specifications = cell(1,n);
cacheOwners = zeros(1,n);
for j = 1:n
    data{j} = sessions(j).data;
    if isempty(cfg.OptoByBlock)
        specifications{j} = struct('targetOrientation',90,'numColumns',p.defaultColumns, ...
            'power',p.defaultPower,'scaling','fixedPerColumn','mask',[]);
    else
        assert(numel(cfg.OptoByBlock)==n,'Provide an explicit opto specification for every block.');
        specifications{j} = cfg.OptoByBlock{j};
    end
    owner = find(cellfun(@(s) isequaln(s,specifications{j}),specifications(1:j-1)),1);
    if ~isempty(owner)
        fullCaches{j} = fullCaches{owner}; cheapCaches{j} = cheapCaches{owner};
        cacheOwners(j) = cacheOwners(owner);
    else
        fullCaches{j} = makeUnifiedV1Cache(encoder,specifications{j},1);
        cheapCaches{j} = makeUnifiedV1Cache(encoder,specifications{j},cfg.FitStride,fullCaches{j});
        cacheOwners(j) = j;
    end
end
result.memoryAudit = auditUnifiedV1Memory(encoder,fullCaches,cheapCaches,data,cacheOwners,cfg.BlockIdx);
for j = 1:n
    parameters = struct('gOpto',0,'etaNorm',1,'sigma',1);
    [~,baseline] = predictUnifiedV1(fullCaches{j},data{j},parameters,1);
    calibration{j} = fitUnifiedV1Block(data{j},baseline,p);
    fprintf('Block %d baseline-only sigma %.6g; bound hit %d\n', ...
        sessions(j).blockIdx,calibration{j}.sigma,calibration{j}.boundHit);
end
testOpto = struct('targetOrientation',90,'numColumns',20,'power',1, ...
    'scaling','fixedPerColumn','mask',[]);
testCache = fullCaches{1};
if ~isequaln(specifications{1},testOpto)
    testCache = makeUnifiedV1Cache(encoder,testOpto,1);
end
result.tests = testUnifiedV1(encoder,testOpto,testCache);
if cfg.SaveFullPopulation, result.encoder = encoder; end
clear encoder testCache baseline
result.calibration = calibration; result.optoSpecifications = specifications;
result.status = 'sanity checks passed; fitting';
save(fullfile(outputDir,'sanity.mat'),'result','-v7.3');
fit = fitUnifiedV1Shared(cheapCaches,data,calibration,p,cfg);
% Finalist reevaluation uses every spatial pixel and every native contrast.
for k = 1:numel(fit.solutions)
    value = 0;
    for j = 1:n
        parameters = struct('gOpto',fit.solutions(k).gOpto(j), ...
            'etaNorm',fit.solutions(k).etaNorm,'sigma',calibration{j}.sigma);
        prediction = predictUnifiedV1(fullCaches{j},data{j},parameters,2:3);
        value = value+mean(unifiedV1Likelihood(prediction,data{j},2:3));
    end
    fit.solutions(k).fullResolutionObjective = value;
    fprintf('Finalist %d: full-resolution opto objective %.6f\n',k,value);
end
[~,order] = sort([fit.solutions.fullResolutionObjective]); fit.solutions = fit.solutions(order);
best = fit.solutions(1); result.fit = fit;
emptyBlock = struct('blockIdx',[],'sessionID',[],'sessionLabel',[], ...
    'powerCluster',[],'modelRow',[],'data',[],'parameters',[], ...
    'prediction',[],'details',[],'NLL',[],'residuals',[], ...
    'BillNLL',[],'WeibullNLL',[],'calibration',[],'boundHits',[], ...
    'metrics',[],'diagnostics',[]);
result.blocks = repmat(emptyBlock,n,1);
for j = 1:n
    e = sessions(j); parameters = struct('gOpto',best.gOpto(j), ...
        'etaNorm',best.etaNorm,'sigma',calibration{j}.sigma);
    [prediction,details] = predictUnifiedV1(fullCaches{j},data{j},parameters);
    item = struct('blockIdx',e.blockIdx,'sessionID',e.sessionID, ...
        'sessionLabel',e.sessionLabel,'powerCluster',e.powerCluster,'modelRow',e.modelRow, ...
        'data',data{j},'parameters',parameters,'prediction',prediction,'details',details, ...
        'NLL',unifiedV1Likelihood(prediction,data{j}),'residuals',data{j}.y-prediction, ...
        'BillNLL',e.BillNLL,'WeibullNLL',e.WeibullNLL,'calibration',calibration{j});
    item.boundHits = struct('sigma',calibration{j}.boundHit, ...
        'etaNorm',best.boundHit(1),'gOpto',best.boundHit(j+1));
    item.metrics = metrics([item.NLL e.BillNLL e.WeibullNLL],[3 3 9 12], ...
        sum(data{j}.total(data{j}.valid)));
    item.diagnostics = exactGridDiagnostics(prediction,data{j});
    result.blocks(j).blockIdx = item.blockIdx;
    result.blocks(j).sessionID = item.sessionID;
    result.blocks(j).sessionLabel = item.sessionLabel;
    result.blocks(j).powerCluster = item.powerCluster;
    result.blocks(j).modelRow = item.modelRow;
    result.blocks(j).data = item.data;
    result.blocks(j).parameters = item.parameters;
    result.blocks(j).prediction = item.prediction;
    result.blocks(j).details = item.details;
    result.blocks(j).NLL = item.NLL;
    result.blocks(j).residuals = item.residuals;
    result.blocks(j).BillNLL = item.BillNLL;
    result.blocks(j).WeibullNLL = item.WeibullNLL;
    result.blocks(j).calibration = item.calibration;
    result.blocks(j).boundHits = item.boundHits;
    result.blocks(j).metrics = item.metrics;
    result.blocks(j).diagnostics = item.diagnostics;
    fprintf('Block %d NLL: columnar %.6f, feature %.6f, Bill %.6f, Weibull %.6f\n', ...
        e.blockIdx,item.NLL,e.BillNLL,e.WeibullNLL);
end
result.status = 'completed initial bounded fit; full-resolution predictions';
result.comparisonCaution = ['Shared parameters minimize an equal-weight endpoint objective; ', ...
    'these are not independently maximized decoder likelihoods. Per-block K=3 counts ', ...
    'shared eta conservatively; use joint K=2*nBlocks+1 and do not sum block IC.'];
joint = sum(vertcat(result.blocks.NLL),1);
nominalN = sum(arrayfun(@(e) sum(e.data.total(e.data.valid)),result.blocks));
result.jointMetrics = metrics(joint,[2*n+1 2*n+1],nominalN);
result.summary = summaryTable(result.blocks);
save(fullfile(outputDir,'results.mat'),'result','-v7.3');
writetable(result.summary,fullfile(outputDir,'summary.csv'));
if cfg.MakePlots
    for j = 1:n
        plotUnifiedV1Block(result.blocks(j),fullfile(outputDir, ...
            sprintf('block-%04d.png',result.blocks(j).blockIdx)));
    end
end
disp(result.summary);
fprintf('Completed initial MVP fit: %s\n',outputDir);
end

function out = metrics(nll,k,n)
out = struct('NLL',nll,'K',k,'nominalN',n,'AIC',2*nll+2*k, ...
    'BIC',2*nll+k*log(n),'AICc',inf(size(k)));
valid = n>k+1;
out.AICc(valid) = out.AIC(valid)+2*k(valid).*(k(valid)+1)./(n-k(valid)-1);
end

function out = exactGridDiagnostics(prediction,data)
% Exact shared contrasts only: no interpolation or approximate matching.
[x,iBase,iCon] = intersect(data.xByCondition{1},data.xByCondition{2});
[x,iShared,iIncon] = intersect(x,data.xByCondition{3});
iBase = iBase(iShared); iCon = iCon(iShared);
out = struct('contrast',x,'matching','exact shared contrasts only', ...
    'deltaBias',zeros(numel(x),2),'deltaMask',zeros(numel(x),2));
for d = 1:2
    baseline = prediction(1,data.valid(1,:),d);
    con = prediction(2,data.valid(2,:),d); incon = prediction(3,data.valid(3,:),d);
    out.deltaBias(:,d) = reshape(con(iCon)-incon(iIncon),[],1);
    out.deltaMask(:,d) = reshape(baseline(iBase)-(con(iCon)+incon(iIncon))/2,[],1);
end
end

function t = summaryTable(blocks)
n = numel(blocks);
t = table([blocks.blockIdx]',string({blocks.sessionLabel})',[blocks.powerCluster]', ...
    'VariableNames',{'BlockIdx','Session','PowerCluster'});
numericNames = {'Sigma','gOpto','etaNorm','NLLColumnar','NLLFeature','NLLBill','NLLWeibull'};
for i = 1:numel(numericNames), t.(numericNames{i}) = nan(n,1); end
t.SigmaBound = false(n,1); t.gOptoBound = false(n,1); t.etaNormBound = false(n,1);
for j = 1:n
    b = blocks(j);
    t.Sigma(j) = b.parameters.sigma; t.gOpto(j) = b.parameters.gOpto;
    t.etaNorm(j) = b.parameters.etaNorm;
    t.NLLColumnar(j) = b.NLL(1); t.NLLFeature(j) = b.NLL(2);
    t.NLLBill(j) = b.BillNLL; t.NLLWeibull(j) = b.WeibullNLL;
    t.SigmaBound(j) = b.boundHits.sigma; t.gOptoBound(j) = b.boundHits.gOpto;
    t.etaNormBound(j) = b.boundHits.etaNorm;
end
end
