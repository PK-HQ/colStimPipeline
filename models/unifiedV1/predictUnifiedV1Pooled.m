function [prediction,details] = predictUnifiedV1Pooled(cache,data,parameters,conditions)
% Gain scales contrast before exact quadratic scaling of cached visual energy.
if nargin<4, conditions = 1:3; end
scaled = data;
if isfield(data,'evaluation'), scaled = data.evaluation; end
for c = conditions
    scaled.xByCondition{c} = parameters.visualGain*scaled.xByCondition{c};
end
if nargout>1
    [prediction,details] = predictUnifiedV1(cache,scaled,parameters,conditions);
else
    prediction = predictUnifiedV1(cache,scaled,parameters,conditions);
end
if isfield(data,'evaluation')
    native = nan([size(data.y),2]);
    for c = conditions
        indices = data.nativeToUnique{c};
        for d = 1:2
            values = prediction(c,data.evaluation.valid(c,:),d);
            native(c,data.valid(c,:),d) = values(indices);
        end
        if nargout>1
            details.DV{c} = details.DV{c}(indices,:,:);
            details.correctSignedDV{c} = details.correctSignedDV{c}(indices,:,:);
            details.normalizationMean{c} = details.normalizationMean{c}(indices,:);
        end
    end
    prediction = native;
end
end
