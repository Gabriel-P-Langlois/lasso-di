function [u,d,state,counts] = meyer_nnls(A,E,s,rhs,free,state,threshold)
%MEYER_NNLS Solve min ||B*u-rhs|| with B = A(:,E)*diag(s).
% Coefficients outside free are nonnegative. E is sorted in the original
% column order. J stores local indices in the order of the QR factors.
% A warm start retains the preceding support with matching signs.
%
% Meyer (2013), Section 3. Remove the most negative constrained coefficient
% first. Once primal feasible, insert the most violated inactive column.
% Break ties by the original column index in both comparisons.

q = numel(E);
counts = struct('initial',0,'insertions',0,'deletions',0,'lsq',0);
if q == 0
    u = zeros(0,1);
    d = -rhs;
    state = [];
    return
end
B = A(:,E);
if issparse(B)
    B = B*spdiags(s,0,q,q);
else
    B = B.*s.';
end
if isempty(state)
    J = find(free);
    state = struct('Q',[],'R',[]);
    if ~issparse(B) && ~isempty(J)
        [state.Q,state.R] = qr(B(:,J),0);
    end
else
    [keep,J] = ismember(state.columns,E);
    if any(keep)
        keep(keep) = state.signs(keep) == s(J(keep));
    end
    removed = find(~keep);
    for i = numel(removed):-1:1
        state = drop_column(state,removed(i));
    end
    J = J(keep);
end

% The active indices fit in a buffer of length q, including during pivots.
r = numel(J);
counts.initial = r;
order = zeros(q,1);
if r > 0
    order(1:r) = J;
end
active = false(q,1);
active(J) = true;
% Detect a repeated working set with constant storage (Brent's method).
anchor = active;
period = 1;
distance = 0;
while true
    u = zeros(q,1);
    J = order(1:r);
    if r > 0
        if issparse(B)
            u(J) = B(:,J)\rhs;
        else
            u(J) = state.R\(state.Q.'*rhs);
        end
        counts.lsq = counts.lsq + 1;
    end
    if any(~isfinite(u))
        error('lasso_di:LeastSquares','The least-squares solution is nonfinite.')
    end
    constrained = u;
    constrained(free) = Inf;
    [worst,j] = min(constrained);
    if worst < 0
        k = find(J == j,1);
        state = drop_column(state,k);
        if k < r
            order(k:r-1) = order(k+1:r);
        end
        r = r-1;
        active(j) = false;
        counts.deletions = counts.deletions + 1;
    else
        d = B*u - rhs;
        gradient = full(-B.'*d);
        if any(~isfinite(gradient))
            error('lasso_di:Gradient','The NNLS gradient is nonfinite.')
        end
        gradient(active | gradient <= threshold(E)) = -Inf;
        [gain,j] = max(gradient);
        if gain == -Inf
            break
        end
        if r >= size(B,1)
            error('lasso_di:Rank','A new column would exceed the row dimension.')
        end
        if ~issparse(B)
            state = append_column(state,B(:,j));
        end
        r = r+1;
        order(r) = j;
        active(j) = true;
        counts.insertions = counts.insertions + 1;
    end
    distance = distance + 1;
    if isequal(active,anchor)
        error('lasso_di:Cycle','Meyer''s algorithm revisited a working set.')
    elseif distance == period
        anchor = active;
        period = 2*period;
        distance = 0;
    end
end

% Pass the support, including its factor order, to the next solve.
removed = find(u(J) == 0);
for i = numel(removed):-1:1
    k = removed(i);
    state = drop_column(state,k);
    J(k) = [];
    counts.deletions = counts.deletions + 1;
end
if isempty(J)
    state = [];
else
    state.columns = E(J);
    state.signs = s(J);
end
end

function state = append_column(state,a)
% Append to a thin QR factorization. Reorthogonalize once to reduce
% cancellation when a is nearly in the span of the current columns.
if isempty(state.Q)
    [state.Q,state.R] = qr(a,0);
    return
end
Q = state.Q;
r = Q.'*a;
v = a - Q*r;
correction = Q.'*v;
v = v - Q*correction;
alpha = norm(v);
if alpha <= size(Q,1)*eps*norm(a)
    error('lasso_di:Rank','The entering column is numerically dependent.')
end
state.Q = [Q,v/alpha];
state.R = [state.R,r+correction; zeros(1,numel(r)),alpha];
end

function state = drop_column(state,k)
% Sparse problems use backslash and store no QR factors.
if isempty(state.Q)
    return
end
[Q,R] = qrdelete(state.Q,state.R,k);
% Deleting from a square factorization can return a full Q.
r = size(R,2);
state.Q = Q(:,1:r);
state.R = R(1:r,:);
end
