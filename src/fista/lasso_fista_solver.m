function [xplus,pplus,num_iters,restarts] = lasso_fista_solver(x,p,t,A,b,...
    tau,max_iters,tol,min_iters,ind,restart)
% lasso_fista_solver    Computes the primal and dual solution of the
%                       LASSO problem
%                       min_{x \in \Rn} \frac{1}{2}\normsq{Ax-b} + t||x||_1
%                       within a certain tolerance level using the
%                       accelerated FISTA algorithm.
%
%   Input
%       x           -   n dimensional col vector. This is used as a warm
%                       start for the fista algorithm, typically using a
%                       primal solution at a different parameter t.
%
%       p           -   Residual A*x-b at the warm start.
%
%       t           -   positive hyperparameter of the LASSO problem.
%       A           -   m by n design matrix of the LASSO problem.
%       b           -   m dimensional col data vector of the LASSO problem.
%       tau         -   positive number used for the acceleration.
%       max_iters   -   positive number
%       tol         -   relative residual-change and KKT tolerance
%       min_iters   -   first iteration at which to check convergence
%       ind         -   optional logical mask of retained columns of A
%       restart     -   enable adaptive gradient restart (default false)
%
%   Output
%       xplus       -   Primal solution to the LASSO problem at 
%                       parameter t with data A and b.
%       pplus       -   Residual A*xplus-b. Divide by t for the dual solution.
%       num_iters   -   Number of iterations taken to calculate the
%                       primal and dual solutions.
%       restarts    -   Number of adaptive gradient restarts.


%% Algorithm
if nargin < 11, restart = false; end
screened = nargin >= 10 && ~isempty(ind) && ~all(ind);
if screened
    fullA = A;
    A = A(:,ind);
    dropped = any(x(~ind) ~= 0);
    x = x(ind);
    if dropped, p = A*x-b; end
end
% Auxiliary variables
xminus = x; pminus = p;
rminus = 1; beta = 0;
restarts = 0;

% Counter for the iterations
num_iters = 0;

% Iterations
for k=1:1:max_iters
    num_iters = num_iters + 1;
    
    % FISTA Variable update
    y = x + beta*(x - xminus);
    tmp2 = tau*(p + beta*(p-pminus));
    tmp1 = y - A.'*tmp2;
    
    % Proximal calculation
    xplus = l1_prox_operator(tmp1,tau*t);
    tmp3 = A*xplus;
    pplus = tmp3-b;
    
    % Small steps trigger a KKT check. Scale stationarity by t.
    if num_iters >= min_iters && norm(pplus-p,inf) <= tol*norm(p,inf)
        g = A.'*pplus;
        nz = xplus ~= 0;
        if norm(g(nz)+t*sign(xplus(nz)),inf) <= t*tol && norm(g(~nz),inf) <= t*(1+tol)
            if ~screened, return, end
            % Restore all columns if a discarded variable violates dual feasibility.
            z = zeros(size(fullA,2),1);
            z(ind) = xplus;
            xplus = z;
            if norm(fullA.'*pplus,inf) <= t*(1+tol), return, end
            screened = false;
            A = fullA;
            x = xplus; xminus = x;
            p = pplus; pminus = p;
            rminus = 1; beta = 0;
            continue
        end
    end

    % O'Donoghue and Candes, adaptive gradient restart, Eq. (12).
    if restart && (y-xplus).'*(xplus-x) > 0
        r = 1; beta = 0;
        if nargout > 3
            restarts = restarts + 1;
        end
    else
        r = 0.5*(1 + sqrt(1 + 4*(rminus^2)));
        beta = (rminus - 1)/r;
    end
    xminus = x; x = xplus;
    pminus = p; p = pplus;
    rminus = r;
end
if screened
    z = zeros(size(fullA,2),1);
    z(ind) = xplus;
    xplus = z;
end
warning('lasso_fista_solver:IterationLimit', ...
    'FISTA reached %d iterations at t = %.16g without convergence.',max_iters,t)
end
