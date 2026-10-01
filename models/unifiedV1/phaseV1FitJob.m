function result = phaseV1FitJob(cache,clusters,cfg,restart,checkpoint,baseline,optoStart)
% Restart zero calibrates baseline once; positive restarts require that result.
if nargin<6, baseline = []; end
if nargin<7, optoStart = []; end
baselineOnly = restart==0;
result = struct('decoder',cache.decoder,'fComplex',cache.fComplex,'restart',restart, ...
    'parameterOrder',{{'gain1','gain2','gain3','sigmaRel1','sigmaRel2','sigmaRel3','gOpto1','gOpto2','gOpto3','etaNorm'}}, ...
    'noiseParameterization','sigmaRel-v1','canonicalVisualDV',cache.canonicalVisualDV, ...
    'sigmaRel',[],'sigmaRaw',[],'SigmaRelBound',[], ...
    'seed',cfg.Seed+restart,'status','started','parameters',[], ...
    'conditionNLL',[],'totalNLL',Inf,'exitflag',0,'baselineExitflag',zeros(1,3), ...
    'evaluations',0,'boundHits',[],'orderingActive',false,'joint',[], ...
    'error','','elapsedSeconds',NaN,'checkpoint',checkpoint, ...
    'baselineParameters',[],'baselineUnit',[],'baselineBounds',[], ...
    'baselineCheckpoint','','baselineEvaluations',0,'baselineScreenEvaluations',0, ...
    'initialOptoUnit',[],'initialOptoParameters',[],'initialNLL',NaN,'initializationSource','production restart');
timer = tic;
try
    validateattributes(cache.canonicalVisualDV,{'numeric'},{'scalar','real','finite','nonzero'});
    bounds = buildUnifiedV1Params();
    lo = [repmat(log(cfg.VisualGainBounds(1)),1,3),repmat(log(cfg.SigmaRelBounds(1)),1,3),zeros(1,3),0];
    hi = [repmat(log(cfg.VisualGainBounds(2)),1,3),repmat(log(cfg.SigmaRelBounds(2)),1,3), ...
        repmat(log1p(cfg.GOptoBounds(2)),1,3),bounds.etaNormBounds(2)];
    initial = [ones(1,3),.5*ones(1,3),ones(1,3),1];
    unit = ([log(initial(1:6)),log1p(initial(7:9)),initial(10)]-lo)./(hi-lo);
    if baselineOnly
        assert(isempty(optoStart),'Opto warm starts cannot recalibrate baseline.');
        assert(isempty(baseline),'Baseline calibration must not receive another calibration.');
        result.parameterOrder = result.parameterOrder(1:6);
        result.conditionNLL = nan(3,3);
        % Screen fixed interior points in the existing transformed coordinates.
        % Keep the original start as an incumbent; use one unchanged-budget local fit.
        [gainStart,sigmaStart] = ndgrid([.1 .5 .9]);
        for c = 1:3
            index = [c c+3]; fun = @(u) loss(replace(unit,index,u),c,1);
            starts = [unit(index);gainStart(:),sigmaStart(:)];
            values = arrayfun(@(s) fun(starts(s,:)),1:size(starts,1));
            assert(all(isfinite(values)),'Nonfinite baseline screening likelihood.');
            [~,bestStart] = min(values);
            [u,value,flag,count] = search(fun,starts(bestStart,:),cfg.BaselineEvaluations);
            unit(index) = u; result.baselineExitflag(c) = flag;
            result.baselineScreenEvaluations = result.baselineScreenEvaluations+numel(values);
            result.evaluations = result.evaluations+count+numel(values);
            q = decode(unit); result.parameters = q(1:6);
            result.baselineParameters = result.parameters; result.baselineUnit = unit(1:6);
            result.baselineBounds = [lo(1:6);hi(1:6)];
            result.conditionNLL(c,1) = value;
            result.status = sprintf('baseline cluster %d complete',c); checkpointSave();
        end
        result.totalNLL = sum(result.conditionNLL(:,1));
        result.baselineCheckpoint = checkpoint; result.baselineEvaluations = result.evaluations;
        result.boundHits = unit(1:6)<=.01 | unit(1:6)>=.99;
        result.exitflag = min(result.baselineExitflag);
    else
        assert(isstruct(baseline) && isfield(baseline,'noiseParameterization') && ...
            strcmp(baseline.noiseParameterization,result.noiseParameterization), ...
            'phaseV1:StaleCheckpoint','Baseline checkpoint uses an obsolete noise parameterization; recalibrate.');
        assert(isequal(baseline.canonicalVisualDV,cache.canonicalVisualDV), ...
            'phaseV1:StaleCheckpoint','Baseline canonical visual DV differs; recalibrate.');
        assert(isstruct(baseline) && strcmp(baseline.status,'complete') && baseline.restart==0, ...
            'Opto restart requires a completed shared baseline calibration.');
        assert(strcmp(baseline.decoder,cache.decoder) && baseline.fComplex==cache.fComplex);
        assert(isequal(baseline.baselineBounds,[lo(1:6);hi(1:6)]) && ...
            numel(baseline.baselineUnit)==6 && all(isfinite(baseline.parameters)) && ...
            all(baseline.baselineUnit>=0 & baseline.baselineUnit<=1));
        unit(1:6) = baseline.baselineUnit;
        result.baselineParameters = baseline.parameters; result.baselineUnit = baseline.baselineUnit;
        result.baselineBounds = baseline.baselineBounds; result.baselineCheckpoint = baseline.checkpoint;
        result.baselineExitflag = baseline.baselineExitflag; result.baselineEvaluations = baseline.evaluations;
        stream = RandStream('mt19937ar','Seed',result.seed);
        if ~isempty(optoStart)
            assert(~cfg.RunJointDiagnostic,'Rescue warm starts must retain the frozen baseline.');
            start = optoStart.parameters;
            validateattributes(start,{'numeric'},{'row','numel',4,'real','finite'});
            assert(all(start(1:3)>=cfg.GOptoBounds(1) & start(1:3)<=cfg.GOptoBounds(2)) && ...
                all(diff(start(1:3))>=0) && start(4)>=0 && start(4)<=bounds.etaNormBounds(2), ...
                'Opto warm start must satisfy the unchanged bounds and ordering.');
            unit(7:10) = ([log1p(start(1:3)),start(4)]-lo(7:10))./(hi(7:10)-lo(7:10));
            result.initializationSource = optoStart.source;
        elseif restart>1
            jitter = .3*(2*rand(stream,1,10)-1);
            unit(7:10) = min(.95,max(.05,unit(7:10)+jitter(7:10)));
        end
        result.initialOptoUnit = unit(7:10);
        q = decode(unit); assert(isequal(q(1:6),baseline.parameters),'Frozen baseline changed.');
        if ~isempty(optoStart)
            result.initialOptoParameters = q(7:10);
            assert(all(abs(result.initialOptoParameters-start)<=1e-12*max(1,abs(start))), ...
                'Warm-start opto values changed beyond coordinate roundoff.');
            result.initialNLL = sum(scores(unit),'all');
            assert(isfinite(result.initialNLL),'Nonfinite rescue initial likelihood.');
        end
        frozen = unit;
        fun = @(u) loss(replace(frozen,7:10,u),1:3,2:3);
        [u,~,flag,count] = search(fun,unit(7:10),cfg.OptoEvaluations);
        unit(7:10) = u; result.exitflag = flag; result.evaluations = result.evaluations+count;
        result.parameters = decode(unit); result.conditionNLL = scores(unit);
        assert(isequal(result.parameters(1:6),baseline.parameters),'Opto fitting changed frozen baseline.');
        result.totalNLL = sum(result.conditionNLL,'all');
        assert(isfinite(result.totalNLL) && all(diff(result.parameters(7:9))>=0), ...
            'Invalid final score or drive ordering.');
        physical = result.parameters;
        transformed = ([log(physical(1:6)),log1p(physical(7:9)),physical(10)]-lo)./(hi-lo);
        result.boundHits = transformed<=.01 | transformed>=.99;
        result.orderingActive = any(diff(physical(7:9))<=1e-6*max(1,max(physical(7:9))));
        result.status = 'constrained complete'; checkpointSave();
        if cfg.RunJointDiagnostic
            [jointUnit,jointNLL,jointFlag,count] = search(@(u) loss(u,1:3,1:3),unit,cfg.JointEvaluations);
            result.joint = struct('parameters',decode(jointUnit),'NLL',jointNLL, ...
                'conditionNLL',scores(jointUnit),'exitflag',jointFlag, ...
                'improvement',result.totalNLL-jointNLL,'evaluations',count);
            result.joint.noiseParameterization = result.noiseParameterization;
            result.joint.parameterOrder = result.parameterOrder;
            result.joint.canonicalVisualDV = cache.canonicalVisualDV;
            result.joint.sigmaRel = result.joint.parameters(4:6);
            result.joint.sigmaRaw = result.joint.sigmaRel*abs(cache.canonicalVisualDV);
            result.joint.SigmaRelBound = jointUnit(4:6)<=.01 | jointUnit(4:6)>=.99;
        end
    end
    result.status = 'complete';
catch exception
    result.status = 'failed'; result.error = getReport(exception,'extended','hyperlinks','off');
end
result.elapsedSeconds = toc(timer); checkpointSave();
fprintf('%s fComplex %.2f restart %d: %s; NLL %.9g; %.1f s.\n', ...
    result.decoder,result.fComplex,result.restart,result.status,result.totalNLL,result.elapsedSeconds);

    function q = decode(u)
        v = lo+u.*(hi-lo); q = [exp(v(1:6)),sort(expm1(v(7:9))),v(10)];
    end
    function value = loss(u,which,conditions)
        q = decode(u); value = 0;
        for c0 = which
            par = struct('visualGain',q(c0),'sigma',q(c0+3)*abs(cache.canonicalVisualDV),'gOpto',q(c0+6),'etaNorm',q(10));
            pc = predictPhaseV1(cache,clusters(c0).data.x,par,conditions);
            value = value+unifiedV1Likelihood(pc,clusters(c0).data,conditions);
        end
    end
    function nll = scores(u)
        q = decode(u); nll = zeros(3,3);
        for c0 = 1:3
            par = struct('visualGain',q(c0),'sigma',q(c0+3)*abs(cache.canonicalVisualDV),'gOpto',q(c0+6),'etaNorm',q(10));
            pc = predictPhaseV1(cache,clusters(c0).data.x,par);
            for condition = 1:3
                nll(c0,condition) = unifiedV1Likelihood(pc,clusters(c0).data,condition);
            end
        end
    end
    function [u,value,flag,count] = search(fun,initialUnit,budget)
        initialValue = fun(initialUnit);
        options = optimset('Display','off','MaxFunEvals',budget,'MaxIter',budget, ...
            'TolX',cfg.Tolerance,'TolFun',cfg.Tolerance);
        [u,~,flag,out] = fminsearch(@bounded,initialUnit,options);
        u = min(1,max(0,u)); value = fun(u); count = out.funcCount+2;
        if value>initialValue, u = initialUnit; value = initialValue; flag = 0; end
        function value = bounded(candidate)
            excess = max(-candidate,0)+max(candidate-1,0);
            if any(excess>0), value = 1e10*(1+sum(excess.^2));
            else, value = fun(candidate); end
        end
    end
    function checkpointSave()
        if numel(result.parameters)>=6
            result.sigmaRel = result.parameters(4:6);
            result.sigmaRaw = result.sigmaRel*abs(cache.canonicalVisualDV);
        end
        if numel(result.boundHits)>=6, result.SigmaRelBound = result.boundHits(4:6); end
        save([checkpoint '.partial.mat'],'result','-v7.3');
        [ok,message] = movefile([checkpoint '.partial.mat'],checkpoint,'f');
        assert(ok,'phaseV1:Checkpoint','%s',message);
    end
end

function u = replace(u,index,value)
u(index) = value;
end
