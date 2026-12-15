function [x,p] = example_lasso
%EXAMPLE_LASSO Solve min ||x||_1 + ||A*x-b||_2^2/(2*t).
A = [1 0 1; 0 1 1];
b = [3; 1];
t = 1;
[x,p] = lasso_di(A,b,t);

% The solution is x = [1; 0; 1]. The dual point p = [-1; 0] certifies it.
% On the support of x, -A'*p equals sign(x). Elsewhere it lies in [-1,1].
disp(table(x,-A.'*p,'VariableNames',{'Coefficient','Subgradient'}))
fprintf('Residual in A*x - b = t*p: %.3g\n',norm(A*x-b-t*p))
end
