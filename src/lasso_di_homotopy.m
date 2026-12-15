function [X,P,t,info] = lasso_di_homotopy(A,b,maxPoints,tol)
%LASSO_DI_HOMOTOPY Trace the lasso solution path through its breakpoints.
%   [X,P,t,info] = lasso_di_homotopy(A,b) uses the experimental variant
%   of Algorithm 2 described after the algorithm in Section 5. Meyer’s
%   method selects a feasible least-squares minimizer at each step. For
%   nonunique directions it does not enforce the least-norm selection.
%
%   A is a real double m-by-n matrix, dense or sparse. The nonzero column
%   b must belong to the range of A. The row t decreases from norm(A'*b,Inf)
%   to zero. X(:,k) and P(:,k) solve the primal and dual problems at t(k).
%   X is sparse for sparse A. info counts NNLS calls, least-squares solves,
%   insertions and deletions over the path.
%
%   lasso_di_homotopy(A,b,maxPoints,tol) includes both endpoints in
%   maxPoints (default 10*m). Exceeding the limit raises an error.
%   The boundary tolerance tol defaults to 1e-8.
%
%   See also LASSO_DI, LASSO_DI_PATH.

[m,n] = size(A);
% 2026-12-14. Use the calibration drivers' storage limit for long paths.
if nargin < 3 || isempty(maxPoints), maxPoints = 10*m; end
if nargin < 4, tol = 1e-8; end
[b,columnNorm] = di_problem(A,b,tol);
validateattributes(maxPoints,{'double'},{'scalar','real','finite','integer','>=',2}, ...
    mfilename,'maxPoints')
t0 = norm(A.'*b,Inf);
if t0 == 0
    error('lasso_di:HomotopyData','Homotopy requires nonzero b in the range of A.')
end

% Allocate solution columns as breakpoints are found.
primal = cell(1,maxPoints);
dual = cell(1,maxPoints);
t = zeros(1,maxPoints);
t(1) = t0;
if issparse(A)
    x = sparse(n,1);
else
    x = zeros(n,1);
end
p = -b/t0;
primal{1} = x;
dual{1} = p;
c = full(A.'*p);
info = struct('nnls',0,'lsq',0,'insertions',0,'deletions',0);
for k = 1:maxPoints-1
    E = find(abs(c) >= 1-tol);
    s = -sign(c(E));
    xE = full(x(E));
    free = xE ~= 0;
    if nnz(x) ~= nnz(free) || any(s.*xE < 0)
        error('lasso_di:Support','The primal support and the dual boundary disagree.')
    end
    rhs = -t(k)*p;
    threshold = (m*eps*norm(rhs))*columnNorm;
    [v,xi,~,work] = meyer_nnls(A,E,s,rhs,free,[],threshold);
    info.nnls = info.nnls + 1;
    info.lsq = info.lsq + work.lsq;
    info.insertions = info.insertions + work.insertions;
    info.deletions = info.deletions + work.deletions;

    % Tplus is the next dual boundary hit. Tminus is the first
    % parameter where a nonzero primal coefficient vanishes.
    % The NNLS normal equations give A(:,fixed)'*xi = 0. Roundoff in
    % these correlations can otherwise create a spurious breakpoint.
    fixed = E(free | v > 0);
    [delta,h] = di_step(A,c,xi,threshold,fixed);
    tPlus = t(k)/(1+t(k)*delta);
    leaving = free & v <= -abs(xE);
    times = -Inf(size(v));
    times(leaving) = t(k)*(1-abs(xE(leaving))./abs(v(leaving)));
    if isinf(delta)
        % With no further dual hit, cancellation at t = 0 can produce
        % a spurious positive crossing and amplify roundoff by 1/t.
        % Measure the endpoint coefficient in units of its contribution to Ax.
        atZero = free & v < 0 & abs(abs(xE)+v).*columnNorm(E) <= m*eps*norm(b);
        times(atZero) = 0;
    end
    t(k+1) = max([tPlus;times]);
    if t(k+1) >= t(k)
        error('lasso_di:NoProgress','The homotopy parameter did not decrease.')
    end

    alpha = 1-t(k+1)/t(k);
    x(E) = xE + alpha*(s.*v);
    x(E(times == t(k+1))) = 0;
    if t(k+1) > 0
        % alpha/t(k+1) = 1/t(k+1) - 1/t(k).
        step = alpha/t(k+1);
        if t(k+1) == tPlus
            step = delta;
        end
        p = p + step*xi;
        c = c + step*h;
    end
    if any(~isfinite(p)) || norm(c,Inf) > 1+tol
        error('lasso_di:DualFeasibility','Lost dual feasibility at breakpoint %d.',k)
    end
    primal{k+1} = x;
    dual{k+1} = p;
    if t(k+1) == 0
        if norm(A*x-b) > tol*norm(b)
            error('lasso_di:Endpoint','The final point fails the basis pursuit constraint.')
        end
        t = t(1:k+1);
        X = [primal{1:k+1}];
        P = [dual{1:k+1}];
        return
    end
end
error('lasso_di:PointLimit','The path did not reach zero in %d points.',maxPoints)
end
