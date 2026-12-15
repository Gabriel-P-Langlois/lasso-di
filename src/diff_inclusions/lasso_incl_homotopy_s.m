function [X,P,t,count_NNLS,count_LSQ] = lasso_incl_homotopy_s(A,b,kmax,tol)
%LASSO_INCL_HOMOTOPY_S Legacy sparse entry point for lasso_incl_homotopy.
[X,P,t,count_NNLS,count_LSQ] = lasso_incl_homotopy(A,b,kmax,tol);
end
