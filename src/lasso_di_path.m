function [X,P,info] = lasso_di_path(A,b,t,p0,tol)
%LASSO_DI_PATH Run Algorithm 1 on a prescribed regularization grid.
%   [X,P,info] = lasso_di_path(A,b,t) solves the problems in lasso_di
%   for decreasing nonnegative parameters t. A is m-by-n and b is m-by-1.
%   X(:,i) and P(:,i) are the primal and dual solutions at t(i). X is
%   sparse for sparse A. Each solve starts from the preceding dual point
%   and reuses the signed support that remains on the boundary.
%
%   lasso_di_path(A,b,t,p0,tol) accepts a feasible initial dual column p0
%   and a tolerance for |A'*p| >= 1-tol (default 1e-8). With [] for p0,
%   start at -b/norm(A'*b,Inf) if defined and zero otherwise.
%   Stop at t*delta >= 1 for t > 0 or an unbounded step for t = 0.
%
%   info(i) reports updates K, nnls calls K+1, least-squares solves lsq,
%   initial support size initial, and Meyer insertions and deletions.
%   Reused columns do not count as insertions. Deletions include removal
%   of zero coefficients before passing the support to the next solve.
%   If basis pursuit is infeasible, X and P omit the last column and
%   info(end).certificate contains the final direction. Infeasibility
%   raises an error if the caller does not request info.
%
%   Algorithm by Gabriel P. Langlois and Jérôme Darbon.
%   See also LASSO_DI, LASSO_DI_HOMOTOPY.

if nargin < 4, p0 = []; end
if nargin < 5, tol = 1e-8; end
[b,columnNorm] = di_problem(A,b,tol);
[m,n] = size(A);
validateattributes(t,{'double'},{'real','finite','nonnegative','vector','nonempty'},mfilename,'t')
if any(diff(t) >= 0)
    error('lasso_di:Grid','Supply strictly decreasing values of t.')
end
if isempty(p0)
    t0 = norm(A.'*b,Inf);
    if t0 == 0
        p = zeros(m,1);
    else
        p = -b/t0;
    end
else
    validateattributes(p0,{'double'},{'real','finite','size',[m,1]},mfilename,'p0')
    p = full(p0);
end
c = full(A.'*p);
if any(~isfinite(c)) || norm(c,Inf) > 1 + tol
    error('lasso_di:InitialPoint','The initial dual point violates norm(A''*p,Inf) <= 1.')
end

nt = numel(t);
if issparse(A)
    X = sparse(n,nt);
else
    X = zeros(n,nt);
end
P = zeros(m,nt);
info = repmat(struct('updates',0,'nnls',0,'lsq',0,'initial',0, ...
    'insertions',0,'deletions',0,'certificate',[]),1,nt);
state = [];
normB = norm(b);
for i = 1:nt
    while true
        E = find(abs(c) >= 1-tol);
        s = -sign(c(E));
        rhs = b + t(i)*p;
        % Allow for cancellation in b + t*p and m-term dot products.
        threshold = (m*eps*max(normB,norm(rhs)))*columnNorm;
        [u,d,state,work] = meyer_nnls(A,E,s,rhs,false(size(E)),state,threshold);
        if info(i).nnls == 0
            info(i).initial = work.initial;
        end
        info(i).nnls = info(i).nnls + 1;
        info(i).lsq = info(i).lsq + work.lsq;
        info(i).insertions = info(i).insertions + work.insertions;
        info(i).deletions = info(i).deletions + work.deletions;
        [delta,h] = di_step(A,c,d,threshold);
        if t(i) > 0 && t(i)*delta >= 1
            p = p + d/t(i);
            c = c + h/t(i);
            break
        elseif t(i) == 0 && isinf(delta)
            if norm(d) > tol*normB
                if b.'*d >= 0 || any(abs(h) > tol*norm(d)*columnNorm)
                    error('lasso_di:Certificate','The final residual does not certify infeasibility.')
                end
                if nargout < 3
                    error('lasso_di:Infeasible','Basis pursuit is infeasible. Request info for the certificate.')
                end
                info(i).certificate = d;
                X = X(:,1:i-1);
                P = P(:,1:i-1);
                return
            end
            break
        end
        next = p + delta*d;
        if isequal(next,p) || any(~isfinite(next))
            error('lasso_di:NoProgress','The dual point stalled or became nonfinite.')
        end
        p = next;
        c = c + delta*h;
        info(i).updates = info(i).updates + 1;
    end
    if any(~isfinite(p)) || norm(c,Inf) > 1+tol
        error('lasso_di:DualFeasibility','Lost dual feasibility at grid index %d.',i)
    end
    if ~isempty(E)
        X(E,i) = s.*u;
    end
    P(:,i) = p;
end
end
