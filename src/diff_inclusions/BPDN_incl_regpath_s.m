function [X,P,count_NNLS,count_LSQ] = BPDN_incl_regpath_s(A,b,p0,t,tol)
%BPDN_INCL_REGPATH_S Legacy sparse entry point for BPDN_incl_regpath.
[X,P,count_NNLS,count_LSQ] = BPDN_incl_regpath(A,b,p0,t,tol);
end
