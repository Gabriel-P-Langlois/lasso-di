function [x,p] = example_basis_pursuit
%EXAMPLE_BASIS_PURSUIT Minimize ||x||_1 subject to A*x = b.
A = sparse([1 0 1; 0 1 1]);
b = [3; 1];
[x,p] = lasso_di(A,b,0);

% Every feasible vector has the form [3-s; 1-s; s]. The median of
% 0, 1 and 3 minimizes |3-s| + |1-s| + |s|, so x = [2; 0; 1].
disp(full(x))
fprintf('Constraint residual: %.3g\n',norm(A*x-b))
fprintf('Primal value: %.12g, dual bound: %.12g\n',norm(x,1),-b.'*p)
end
