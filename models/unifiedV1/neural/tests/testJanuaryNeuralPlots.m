function tests=testJanuaryNeuralPlots
% Graphics-only regressions: no neural data, bootstrap, evaluator or optimizer.
tests=functiontests(localfunctions);
end

function testBoundaryAndNearBoundaryLimits(testCase)
domain=[0 .001 .015 .5 1]; % Multiple nonuniform intervals exposed old vector bug.
for column=[false true]
    values=domain; if column, values=values'; end
    for center=[0 eps(1) 1-eps(1) 1 -eps(1) 1+eps(1)]
        limits=januaryNeuralPlotLimits(values,center);
        verifySize(testCase,limits,[1 2]);
        verifyTrue(testCase,all(isfinite(limits)));
        verifyGreaterThan(testCase,limits(2),limits(1));
        verifyGreaterThanOrEqual(testCase,limits(1),0);
        verifyLessThanOrEqual(testCase,limits(2),1);
        clipped=min(1,max(0,center));
        verifyLessThanOrEqual(testCase,limits(1),clipped);
        verifyGreaterThanOrEqual(testCase,limits(2),clipped);
    end
end
verifyEqual(testCase,januaryNeuralPlotLimits(domain,0),[0 1/6],'AbsTol',eps(1));
verifyEqual(testCase,januaryNeuralPlotLimits(domain,1),[5/6 1],'AbsTol',eps(1));
end

function testConstantEmptyAndTinyRanges(testCase)
ranges={zeros(8,1),ones(1,8),[NaN Inf -Inf],[],[1 1+eps(1)], ...
    [realmax realmax],[-realmax -realmax],[-realmax realmax]};
for k=1:numel(ranges)
    ordinary=januaryNeuralPlotLimits(ranges{k});
    zoom=januaryNeuralPlotLimits(ranges{k},0);
    verifySize(testCase,ordinary,[1 2]); verifySize(testCase,zoom,[1 2]);
    verifyTrue(testCase,all(isfinite([ordinary zoom])));
    verifyGreaterThan(testCase,ordinary(2),ordinary(1));
    verifyGreaterThan(testCase,zoom(2),zoom(1));
end
verifyEqual(testCase,januaryNeuralPlotLimits([0 1],NaN),[1/3 2/3],'AbsTol',eps(1));
end

function testFiveFiguresAtExactBoundary(testCase)
% N3 at the upper gain / lower eta boundaries, on a multi-point row grid.
% Nonconstant observations ensure this test reaches the original line 84.
result=fixture(false,false); result.Fit.Models(4).Parameters=[1 0];
exerciseFigures(testCase,result);
end

function testFiveFiguresNearBoundaryWithConstantObservations(testCase)
% Also catches collapsed observed/predicted axes and column-grid shapes.
result=fixture(true,true);
result.Fit.Models(4).Parameters=[eps(1) 10-eps(10)];
exerciseFigures(testCase,result);
end

function exerciseFigures(testCase,result)
folder=tempname; mkdir(folder); cleanup=onCleanup(@() rmdir(folder,'s'));
before=result;
files=plotJanuaryNeuralFit(result,folder);
verifyEqual(testCase,result,before);
verifyEqual(testCase,numel(files),5);
for k=1:numel(files)
    info=dir(files{k}); verifyFalse(testCase,isempty(info));
    if ~isempty(info), verifyGreaterThan(testCase,info.bytes,0); end
end
end

function result=fixture(constant,columnGrid)
orientation=repelem([0;0;90;90],2);
contrast=repelem([0;40;0;40],2);
target=repmat(["T0";"T90"],4,1);
delta=(-4:3)'*1e-4;
if constant, delta(:)=0; end
summary=table(orientation,contrast,target,(1:8)',repelem((1:4)',2), ...
    delta,delta,delta,'VariableNames',{'VisualOrientation','Contrast','Target', ...
    'R4Condition','R2Condition','EmpiricalDelta','CI95Low','CI95High'});
models=repmat(struct('Model',"",'Parameters',[.5 5], ...
    'Prediction',delta,'Objective',1),4,1);
ratios=table();
for k=1:4
    models(k).Model="N"+string(k-1);
    ratios=[ratios;table(repmat(models(k).Model,4,1),ones(4,1),ones(4,1), ...
        .8*ones(4,1),1.2*ones(4,1),'VariableNames',{'Model', ...
        'EmpiricalMagnitude40Over0','ModelMagnitude40Over0', ...
        'BootstrapRatioLow','BootstrapRatioHigh'})]; %#ok<AGROW>
end
g=[0 .01 .3 1]; eta=[0 .01 2 10];
opt=[1 0]; if columnGrid, opt=[eps(1) 10-eps(10)]; end
models(4).Parameters=opt;
[X,Y]=meshgrid(log1p(g),eta); objective=1+(X-log1p(opt(1))).^2+(Y-opt(2)).^2;
if columnGrid, g=g'; eta=eta'; end
fit=struct('Models',models,'GridGOpto1',g,'GridEtaNorm',eta, ...
    'GridObjective',objective, ...
    'GProfile',table(g(:),min(objective,[],1)','VariableNames',{'gOpto1','Objective'}), ...
    'EtaProfile',table(eta(:),min(objective,[],2),'VariableNames',{'etaNorm','Objective'}));
result=struct('Bootstrap',struct('Summary',summary),'Fit',fit, ...
    'Metrics',table(zeros(4,1),ones(4,1),'VariableNames',{'RMSE','SignAgreementAll8'}), ...
    'ContrastRatios',ratios,'Identifiability',struct('Increment',1));
end
