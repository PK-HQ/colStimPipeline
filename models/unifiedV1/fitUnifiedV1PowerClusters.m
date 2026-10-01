function fit = fitUnifiedV1PowerClusters(cache,clusters,p,cfg,ordered,checkpointFile)
% Independent decoder hypotheses; all scores use native Merged nominal counts.
names = {'Columnar','Feature-conjunction'};
lo = [repmat(log(cfg.VisualGainBounds(1)),1,3), ...
    repmat(log(p.sigmaBounds(1)),1,3),repmat(log1p(p.gOptoBounds(1)),1,3),p.etaNormBounds(1)];
hi = [repmat(log(cfg.VisualGainBounds(2)),1,3), ...
    repmat(log(p.sigmaBounds(2)),1,3),repmat(log1p(p.gOptoBounds(2)),1,3),p.etaNormBounds(2)];
emptyHypothesis = struct('name','','decoderIndex',[],'baseline',[], ...
    'calibrationParameters',[],'constrained',[],'joint',[], ...
    'NLLImprovement',NaN,'baselineRatio',[],'diagnosticFlag',false);
fit = struct('scoreLabel','Merged nominal-count NLL','orderedGOpto',ordered, ...
    'orderingMethod','sort three bounded log1p drive coordinates if delivered power is ordered', ...
    'parameterNames',{{'visualGain1','visualGain2','visualGain3', ...
    'sigma1','sigma2','sigma3','gOpto1','gOpto2','gOpto3','etaNorm'}}, ...
    'bounds',struct('visualGain',cfg.VisualGainBounds,'sigma',p.sigmaBounds, ...
    'gOpto',p.gOptoBounds,'etaNorm',p.etaNormBounds), ...
    'hypotheses',repmat(emptyHypothesis,2,1));
for decoder = 1:2
    fprintf('\n%s: baseline-only visual calibration.\n',names{decoder});
    unit = encode([ones(1,3),0.5*ones(1,3),ones(1,3),1]);
    baseline = cell(1,3);
    for c = 1:3
        indices = [c c+3];
        fun = @(u) baselineObjective(u,unit,c,decoder);
        [best,restarts] = multistart(fun,unit(indices),cfg.BaselineEvaluations,cfg);
        unit(indices) = best.unit;
        baseline{c} = struct('restarts',restarts,'NLL',best.objective, ...
            'converged',best.exitflag>0);
    end
    calibrated = decode(unit);
    fit.hypotheses(decoder).name = names{decoder};
    fit.hypotheses(decoder).decoderIndex = decoder;
    fit.hypotheses(decoder).baseline = baseline;
    fit.hypotheses(decoder).calibrationParameters = calibrated;
    save(checkpointFile,'fit','-v7.3');
    fun = @(u) optoObjective(u,unit,decoder);
    [best,restarts] = multistart(fun,unit(7:10),cfg.OptoEvaluations,cfg);
    constrainedUnit = unit; constrainedUnit(7:10) = best.unit;
    fit.hypotheses(decoder).constrained = package(constrainedUnit,decoder,restarts,4);
    fit.hypotheses(decoder).constrained.converged = ...
        fit.hypotheses(decoder).constrained.converged && ...
        all(cellfun(@(b) b.converged,baseline));
    save(checkpointFile,'fit','-v7.3');
    fprintf('%s constrained total Merged nominal-count NLL: %.9g\n', ...
        names{decoder},fit.hypotheses(decoder).constrained.totalNLL);
    fun = @(u) objective(u,decoder,1:3);
    [best,restarts] = multistart(fun,constrainedUnit,cfg.JointEvaluations,cfg);
    fit.hypotheses(decoder).joint = package(best.unit,decoder,restarts,10);
    a = fit.hypotheses(decoder).constrained;
    b = fit.hypotheses(decoder).joint;
    improvement = a.totalNLL-b.totalNLL;
    assert(improvement>=-1e-7,'Joint diagnostic must include constrained solution as a candidate.');
    ratio = b.parameterVector(1:6)./a.parameterVector(1:6);
    flag = any(abs(log(ratio))>log(cfg.BaselineChangeFactor)) || ...
        improvement>cfg.DiagnosticNLLThreshold;
    fit.hypotheses(decoder).NLLImprovement = improvement;
    fit.hypotheses(decoder).baselineRatio = ratio;
    fit.hypotheses(decoder).diagnosticFlag = flag;
    save(checkpointFile,'fit','-v7.3');
    fprintf('%s joint diagnostic improvement %.9g; baseline ratios %s; flag %d.\n', ...
        names{decoder},improvement,mat2str(ratio,4),flag);
end

    function q = decode(u)
        v = lo+u.*(hi-lo);
        q = [exp(v(1:6)),expm1(v(7:9)),v(10)];
        if ordered, q(7:9) = sort(q(7:9)); end
    end
    function u = encode(q)
        v = [log(q(1:6)),log1p(q(7:9)),q(10)];
        u = (v-lo)./(hi-lo);
    end
    function value = baselineObjective(u,base,c,d)
        base([c c+3]) = u; q = decode(base);
        parameters = parametersFor(q,c); parameters.gOpto = 0;
        prediction = predictUnifiedV1Pooled(cache,clusters(c).data,parameters,1);
        scores = unifiedV1Likelihood(prediction,clusters(c).data,1);
        value = scores(d);
    end
    function value = optoObjective(u,base,d)
        base(7:10) = u; value = objective(base,d,2:3);
    end
    function value = objective(u,d,conditions)
        q = decode(u); value = 0;
        for c = 1:3
            prediction = predictUnifiedV1Pooled(cache,clusters(c).data,parametersFor(q,c),conditions);
            scores = unifiedV1Likelihood(prediction,clusters(c).data,conditions);
            value = value+scores(d);
        end
    end
    function out = package(u,d,restarts,nFree)
        q = decode(u);
        empty = struct('parameters',[],'conditionNLL',[],'totalNLL',[], ...
            'prediction',[],'details',[],'residuals',[],'boundHits',[]);
        out = struct('parameterVector',q,'etaNorm',q(10),'totalNLL',0, ...
            'clusters',repmat(empty,3,1),'restarts',restarts, ...
            'freeParametersAtFinalStage',nFree,'totalEstimatedParameters',10, ...
            'converged',any([restarts.exitflag]>0 & abs([restarts.objective]-min([restarts.objective]))<1e-6));
        physicalUnit = encode(q);
        for c = 1:3
            parameters = parametersFor(q,c);
            [prediction,details] = predictUnifiedV1Pooled(cache,clusters(c).data,parameters);
            nll = zeros(1,3);
            for condition = 1:3
                scores = unifiedV1Likelihood(prediction,clusters(c).data,condition);
                nll(condition) = scores(d);
                details.DV{condition} = details.DV{condition}(:,:,d);
                details.correctSignedDV{condition} = details.correctSignedDV{condition}(:,:,d);
            end
            out.clusters(c).parameters = parameters;
            out.clusters(c).conditionNLL = nll; out.clusters(c).totalNLL = sum(nll);
            out.clusters(c).prediction = prediction(:,:,d);
            out.clusters(c).details = details;
            out.clusters(c).residuals = clusters(c).data.y-prediction(:,:,d);
            indices = [c c+3 c+6 10];
            out.clusters(c).boundHits = physicalUnit(indices)<=0.01 | physicalUnit(indices)>=0.99;
            out.totalNLL = out.totalNLL+sum(nll);
        end
        out.orderingActive = ordered && any(diff(q(7:9))<=1e-6*max(1,max(q(7:9))));
    end
end

function p = parametersFor(q,c)
p = struct('visualGain',q(c),'sigma',q(c+3),'gOpto',q(c+6),'etaNorm',q(10));
end

function [best,restarts] = multistart(fun,initial,budget,cfg)
% Bounded deterministic simplex; preserve the initial point as a candidate.
stream = RandStream('mt19937ar','Seed',cfg.Seed);
starts = repmat(initial,cfg.NStarts,1);
if cfg.NStarts>1
    starts(2:end,:) = min(1,max(0,starts(2:end,:)+ ...
        0.25*(2*rand(stream,cfg.NStarts-1,numel(initial))-1)));
end
empty = struct('unit',[],'objective',Inf,'exitflag',0,'evaluations',0);
restarts = repmat(empty,cfg.NStarts,1);
best = empty; best.unit = initial; best.objective = fun(initial);
for k = 1:cfg.NStarts
    options = optimset('Display','off','MaxFunEvals',budget,'MaxIter',budget, ...
        'TolX',cfg.Tolerance,'TolFun',cfg.Tolerance);
    [u,~,flag,output] = fminsearch(@boundedObjective,starts(k,:),options);
    u = min(1,max(0,u)); value = fun(u);
    restarts(k).unit = u; restarts(k).objective = value;
    restarts(k).exitflag = flag; restarts(k).evaluations = output.funcCount;
    if value<best.objective, best = restarts(k); end
    fprintf('  restart %d/%d: Merged nominal-count NLL %.9g, exit %d, evaluations %d\n', ...
        k,cfg.NStarts,value,flag,output.funcCount);
end
% Include the incumbent in convergence accounting and checkpoint output.
restarts(end+1) = best;
    function value = boundedObjective(u)
        excess = max(-u,0)+max(u-1,0);
        if any(excess>0)
            value = 1e10+1e10*sum(excess.^2);
        else
            value = fun(u);
            if ~isfinite(value), value = 1e100; end
        end
    end
end
