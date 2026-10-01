function nll = unifiedV1Likelihood(prediction,data,conditions)
% Nominal binomial NLL, same omitted combinatorial constant as Bill.
if nargin<3, conditions = 1:3; end
use = false(size(data.valid)); use(conditions,:) = data.valid(conditions,:);
nll = inf(1,size(prediction,3));
for d = 1:size(prediction,3)
    pc = prediction(:,:,d); pc = pc(use);
    if ~isreal(pc) || any(~isfinite(pc)) || any(pc<0 | pc>100), continue; end
    probability = min(max(pc/100,1e-10),1-1e-10);
    total = data.total(use); success = data.success(use);
    nll(d) = -sum(success.*log(probability)+(total-success).*log1p(-probability));
end
end
