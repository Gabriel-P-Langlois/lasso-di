function [X,P,t,count_NNLS,count_LSQ] = BPDN_incl_homotopy_s(A,b,kmax,tol)
%BPDN_INCL_HOMOTOPY_S Legacy sparse entry point for BPDN_incl_homotopy.
[X,P,t,count_NNLS,count_LSQ] = BPDN_incl_homotopy(A,b,kmax,tol);
end
