function limits=januaryNeuralPlotLimits(values,center)
%JANUARYNEURALPLOTLIMITS Finite increasing display limits, always a 1-by-2 row.
% One input: pad a plotted data range. Two inputs: zoom around center,
% clipped to a nondegenerate sampled domain. Only graphics limits change.
validateattributes(values,{'numeric'},{'real'});
values=double(values(:)); values=values(isfinite(values));
if nargin>1
    validateattributes(center,{'numeric'},{'real','scalar'});
    center=double(center);
end
if isempty(values)
    if nargin>1 && isfinite(center), values=center; else, values=0; end
end
lower=min(values); upper=max(values);
if lower==upper
    % A singleton/constant domain cannot bound a nonzero display interval.
    % Expand only the displayed axis; do not change data or fit bounds.
    scale=max(1,abs(lower)); padding=max(.08*abs(lower),eps(scale));
    limits=[max(-realmax,lower-padding) min(realmax,upper+padding)];
elseif nargin==1
    % Scale before subtracting to avoid overflow in a wide signed range.
    padding=.08*upper-.08*lower;
    limits=[max(-realmax,lower-padding) min(realmax,upper+padding)];
else
    if ~isfinite(center), center=lower/2+upper/2; end
    center=min(upper,max(lower,center));
    % Scalar DOMAIN span, not the vector of successive grid differences.
    radius=max(upper/6-lower/6,.06);
    limits=[max(lower,center-radius) min(upper,center+radius)];
    % Rounding can erase a narrow half-window at a domain endpoint.
    if limits(1)>=limits(2), limits=[lower upper]; end
end
assert(isequal(size(limits),[1 2]) && all(isfinite(limits)) && limits(1)<limits(2), ...
    'unifiedV1:neural:PlotLimits','Display limits must be two finite increasing scalars.');
end
