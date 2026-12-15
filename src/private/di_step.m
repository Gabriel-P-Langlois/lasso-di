function [delta,h] = di_step(A,c,d,threshold,fixed)
%DI_STEP First boundary hit along p + delta*d, where c = A'*p.
% Solve c(j) + delta*h(j) = sign(h(j)) on each moving coordinate.
% This also covers c(j) = 0 and avoids division by zero.
h = full(A.'*d);
moving = abs(h) > threshold;
if nargin == 5
    moving(fixed) = false;
end
if any(moving)
    rates = h(moving);
    delta = min((1 - sign(rates).*c(moving))./abs(rates));
else
    delta = Inf;
end
if any(~isfinite(h)) || delta <= 0 || (any(moving) && ~isfinite(delta))
    error('lasso_di:NoProgress','The dual step is nonpositive or nonfinite.')
end
end
