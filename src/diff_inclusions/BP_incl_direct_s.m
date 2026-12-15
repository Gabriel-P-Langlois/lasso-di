function [x,p,count_NNLS,count_LSQ] = BP_incl_direct_s(A,b,p0,tol)
%BP_INCL_DIRECT_S Legacy sparse entry point for BP_incl_direct.
[x,p,count_NNLS,count_LSQ] = BP_incl_direct(A,b,p0,tol);
end
