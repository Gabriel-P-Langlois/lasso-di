function [x,p,count_NNLS,count_LSQ] = BP_incl_direct(A,b,p0,tol)
%BP_INCL_DIRECT Legacy entry point for Algorithm 1 at t = 0.
[x,p,count_NNLS,count_LSQ] = lasso_incl_regpath(A,b,p0,0,tol);
end
