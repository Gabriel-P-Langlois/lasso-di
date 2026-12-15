function [X,P,count_NNLS,count_LSQ] = lasso_incl_regpath(A,b,p0,t,tol)
%LASSO_INCL_REGPATH Legacy argument order and totals for lasso_di_path.
[X,P,info] = lasso_di_path(A,b,t,p0,tol);
if ~isempty(info(end).certificate)
    error('lasso_di:Infeasible','Use lasso_di_path to obtain the certificate.')
end
count_NNLS = sum([info.nnls]);
count_LSQ = sum([info.lsq]);
end
