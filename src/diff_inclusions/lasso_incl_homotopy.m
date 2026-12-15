function [X,P,t,count_NNLS,count_LSQ] = lasso_incl_homotopy(A,b,kmax,tol)
%LASSO_INCL_HOMOTOPY Legacy path outputs and work totals.
% The Gaussian example supplies tol as the third argument.
if nargin == 3
    tol = kmax;
    kmax = [];
end
[X,P,t,info] = lasso_di_homotopy(A,b,kmax,tol);
count_NNLS = info.nnls;
count_LSQ = info.lsq;
end
