function [X,t] = example_regularization_path
%EXAMPLE_REGULARIZATION_PATH Compare a prescribed grid with the breakpoints.
A = [1 0 1; 0 1 1];
b = [3; 1];

% Algorithm 1 reuses the preceding dual point at each parameter.
t = [4 3 2 1 0];
[X,~,info] = lasso_di_path(A,b,t);
disp(table(t.',X.',[info.updates].',[info.nnls].', ...
    'VariableNames',{'t','Coefficients','Updates','NNLSCalls'}))

% Algorithm 2 finds the breakpoints without a grid. The first coefficient
% becomes positive below t = 2. The last row solves basis pursuit.
[Y,~,knots] = lasso_di_homotopy(A,b);
disp(table(knots.',Y.','VariableNames',{'Breakpoint','Coefficients'}))
end
