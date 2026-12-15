function [X,P,count_NNLS,count_LSQ] = lasso_incl_regpath_s(A,b,p0,t,tol)
%LASSO_INCL_REGPATH_S Legacy sparse entry point for lasso_incl_regpath.
[X,P,count_NNLS,count_LSQ] = lasso_incl_regpath(A,b,p0,t,tol);
end
