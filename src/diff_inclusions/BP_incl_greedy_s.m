function [x,p,count_NNLS,count_LSQ] = BP_incl_greedy_s(A,b,tol)
%BP_INCL_GREEDY_S Legacy sparse entry point for BP_incl_greedy.
[x,p,count_NNLS,count_LSQ] = BP_incl_greedy(A,b,tol);
end
