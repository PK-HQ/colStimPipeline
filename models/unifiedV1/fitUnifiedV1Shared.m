function fit = fitUnifiedV1Shared(caches,data,calibration,p,options)
% Symmetric shared-perturbation objective, not independent decoder MLEs.
n = numel(data); dim = n+1;
stream = RandStream('mt19937ar','Seed',options.Seed);
starts = rand(stream,options.NStarts,dim);
starts(1,:) = [0.1 repmat(log1p(1)/log1p(p.gOptoBounds(2)),1,n)];
if options.NStarts>=2, starts(2,:) = [0.01 repmat(0.6,1,n)]; end
if options.NStarts>=3, starts(3,:) = [0.5 repmat(0.3,1,n)]; end
solutions = repmat(struct('unit',[],'etaNorm',[],'gOpto',[], ...
    'objective',Inf,'evaluations',0,'mesh',NaN,'converged',false,'boundHit',[]),options.NStarts,1);
for k = 1:options.NStarts
    [u,value,count,mesh] = search(starts(k,:),@objective,options.MaxEvaluations);
    solutions(k).unit = u; solutions(k).etaNorm = u(1)*p.etaNormBounds(2);
    solutions(k).gOpto = expm1(u(2:end)*log1p(p.gOptoBounds(2)));
    solutions(k).objective = value; solutions(k).evaluations = count;
    solutions(k).mesh = mesh; solutions(k).converged = mesh<=options.MeshTolerance;
    solutions(k).boundHit = u<0.01 | u>0.99;
    fprintf('Unified restart %d/%d: coarse opto objective %.6f, evaluations %d, mesh %.4g\n', ...
        k,options.NStarts,value,count,mesh);
end
[~,order] = sort([solutions.objective]); fit.solutions = solutions(order);
fit.objectiveDefinition = 'sum sessions of mean(columnar NLL, feature NLL), opto observations only';
fit.optimization = options; fit.stride = caches{1}.stride;
    function value = objective(u)
        value = 0; eta = u(1)*p.etaNormBounds(2);
        gains = expm1(u(2:end)*log1p(p.gOptoBounds(2)));
        for j = 1:n
            parameters = struct('etaNorm',eta,'gOpto',gains(j),'sigma',calibration{j}.sigma);
            prediction = predictUnifiedV1(caches{j},data{j},parameters,2:3);
            value = value+mean(unifiedV1Likelihood(prediction,data{j},2:3));
        end
        if ~isfinite(value), value = 1e100; end
    end
    function [u,best,count,mesh] = search(u,fun,budget)
        best = fun(u); count = 1; mesh = 0.25;
        while count+2*dim<=budget && mesh>options.MeshTolerance
            next = u; nextValue = best;
            for j = 1:dim
                for direction = [-1 1]
                    candidate = u; candidate(j) = min(1,max(0,u(j)+direction*mesh));
                    value = fun(candidate); count = count+1;
                    if value<nextValue, next = candidate; nextValue = value; end
                end
            end
            if nextValue<best
                u = next; best = nextValue;
            else
                mesh = mesh/2;
            end
        end
    end
end
