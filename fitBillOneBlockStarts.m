function result = fitBillOneBlockStarts(objective, reference, lb, ub, cfg)
%FITBILLONEBLOCKSTARTS Space-filling screening and bounded local refinements.
% objective(fullParameters, trialsPerLevel, seed) returns NLL and predictions.
free = find(ub > lb);
assert(all(ub >= lb) && all(isfinite([lb ub])), 'Invalid finite bounds.');
reference = min(max(reference, lb), ub);
stream = RandStream('mt19937ar', 'Seed', cfg.startSeed);
d = numel(free);
starts = zeros(cfg.nStarts, d);
for j = 1:d
    starts(:,j) = (randperm(stream, cfg.nStarts)' - rand(stream,cfg.nStarts,1)) / cfg.nStarts;
end
if d > 0
    starts(1,:) = (reference(free)-lb(free))./(ub(free)-lb(free));
end
screenNLL = inf(cfg.nStarts,1);
for i = 1:cfg.nStarts
    screenNLL(i) = objective(unpack(starts(i,:)), cfg.cheapTrials, cfg.simSeed);
end
[~, order] = sort(screenNLL);
order = order(isfinite(screenNLL(order)));
assert(~isempty(order), 'BillOneBlock:NoValidStarts', 'All starting points were invalid.');
order = order(1:min(cfg.nKeep,numel(order)));
if d > 0
    assert(exist('patternsearch','file') == 2, 'BillOneBlock:MissingSolver', ...
        'This experiment requires patternsearch (Global Optimization Toolbox).');
    options = optimoptions('patternsearch', 'Display','off', ...
        'UseCompletePoll',true, 'UseParallel',false, 'InitialMeshSize',0.1, ...
        'MeshTolerance',0.002, 'MaxFunctionEvaluations',cfg.maxEvaluations);
end
solutions = struct([]);
for i = 1:numel(order)
    u0 = starts(order(i),:);
    if d == 0
        u = u0; exitflag = 1; output = struct();
    else
        [u,~,exitflag,output] = patternsearch( ...
            @(v) objective(unpack(v),cfg.cheapTrials,cfg.simSeed), ...
            u0,[],[],[],[],zeros(1,d),ones(1,d),[],options);
    end
    p = unpack(u);
    solutions(i).parameters = p;
    solutions(i).startParameters = unpack(u0);
    solutions(i).screenIndex = order(i);
    solutions(i).cheapNLL = objective(p,cfg.cheapTrials,cfg.simSeed);
    solutions(i).exitflag = exitflag;
    solutions(i).optimizerOutput = output;
    seedNLL = nan(numel(cfg.finalSeeds),1);
    predictions = [];
    for s = 1:numel(cfg.finalSeeds)
        [seedNLL(s),predictions(:,:,s)] = objective(p,cfg.finalTrials,cfg.finalSeeds(s)); %#ok<AGROW>
    end
    solutions(i).seedNLL = seedNLL;
    solutions(i).predictionsBySeed = predictions;
    solutions(i).predictions = mean(predictions,3);
    solutions(i).NLL = mean(seedNLL);
    solutions(i).NLLSeedSD = std(seedNLL);
    solutions(i).boundHit = any(u < 0.01 | u > 0.99);
    fprintf('Finalist %d/%d: high-budget mean NLL %.6g; exit %d\n', ...
        i,numel(order),solutions(i).NLL,exitflag);
end
[~, ranking] = sort([solutions.NLL]);
result.solutions = solutions(ranking);
result.screenStartsUnit = starts;
result.screenNLL = screenNLL;
result.lb = lb; result.ub = ub; result.free = free;
result.cfg = cfg;

    function p = unpack(u)
        p = lb;
        p(free) = lb(free) + reshape(u,1,[]).*(ub(free)-lb(free));
    end
end
