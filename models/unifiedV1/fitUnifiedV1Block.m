function calibration = fitUnifiedV1Block(data,baselineDetails,p)
% One shared noise scale, fitted ONLY to baseline observations then frozen.
signed = baselineDetails.correctSignedDV{1};
objective = @(logSigma) baselineLoss(exp(logSigma),signed,data);
[logSigma,value,exitflag] = fminbnd(objective,log(p.sigmaBounds(1)), ...
    log(p.sigmaBounds(2)),optimset('Display','off','TolX',1e-5));
calibration = struct('sigma',exp(logSigma),'objective',value,'exitflag',exitflag, ...
    'bounds',p.sigmaBounds,'baselineOnly',true,'sharedAcrossDecoders',true);
u = (logSigma-log(p.sigmaBounds(1)))/diff(log(p.sigmaBounds));
calibration.boundHit = u<0.01 || u>0.99;
end
function value = baselineLoss(sigma,signed,data)
prediction = nan([size(data.y),2]);
for d = 1:2
    probability = mean(0.5*erfc(-signed(:,:,d)/sigma/sqrt(2)),2);
    prediction(1,data.valid(1,:),d) = probability*100;
end
value = mean(unifiedV1Likelihood(prediction,data,1));
end
