% Section 6 accuracy experiment. Run summarize_dense to plot the saved results.
%% Initialization
% Filename
name = "dense_spear548_1_2";

% lasso
tol = 1e-08;

% GLMNET
options = glmnetSet;
options.thresh = 1e-4; options.maxit = 10^5;

% Others
tol_mlasso = 1e-4;
tol_fista = 1e-4;


%% Load data
randomState = rng;
matlabVersion = version;
load './../../data/l1_testset_data/spear_inst_548.mat'
[m,n] = size(A);

% Calculate the smallest hyperparameter for which we have the trivial
% primal solution (zero) and dual solution
t0 = norm(A.'*b,inf);
x0 = zeros(n,1);
p0 = -b/t0;


%% Solve lasso using various algorithms
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% lasso_incl_homotopy algorithm
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
max_nb_pts = 10*m;
disp('0. Running the lasso homotopy solver...')
tic
[~,sol_hlasso_p,t,homotopyInfo] = lasso_di_homotopy(A,b,max_nb_pts,tol);
time_hlasso_alg = toc;
disp(['Done. Total time = ', num2str(time_hlasso_alg), ' seconds.'])
disp(['Total number of NNLS solves: ', num2str(homotopyInfo.nnls), '.'])
disp(' ')

kmax = length(t);


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Diff. Inclusions: lasso
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
disp('1. Running the differential inclusions lasso algorithm...')
tic
[sol_incl_x,sol_incl_p,pathInfo] = lasso_di_path(A,b,t,p0,tol);
time_incl_alg = toc;
disp(['Done. Total time = ', num2str(time_incl_alg), ' seconds.'])
disp(['Total number of NNLS solves: ', num2str(sum([pathInfo.nnls])), '.'])
disp(['Total number of linsolve calls: ', num2str(sum([pathInfo.lsq]))])
disp(' ')


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% GLMNET
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
sol_glmnet_p = zeros(m,kmax-1);
options.lambda = t(1:end-1);
options.alpha = 1;
options.intr = false;
options.standardize = false;


% Run the external GLMNET package
disp('4. Running GLMNET for the lasso problem \w Reltol = tol')
tic
fit = glmnet(sqrt(m)*A,sqrt(m)*b, 'gaussian', options);

% Trim x solution and compute the dual solution
sol_glmnet_x = fit.beta;
for k=1:1:kmax-1
    sol_glmnet_p(:,k) = (A*sol_glmnet_x(:,k)-b)/(t(k));
end
time_glmnet_alg_1 = toc;
disp(['Done. Total time = ', num2str(time_glmnet_alg_1), ' seconds.'])
disp(' ')


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% MATLAB's integrated LASSO
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

sol_mlasso_p = zeros(m,kmax-1);

% Run MATLAB's native lasso solver, flip it, and rescale the dual solution
disp("5. Running MATLAB's integrated LASSO algorithm for the lasso problem...")
tic
sol_mlasso_x = lasso(sqrt(m)*A,sqrt(m)*b, 'lambda', options.lambda, ...
    'Intercept', false, 'Standardize', false, 'RelTol', tol_mlasso);
sol_mlasso_x = flip(sol_mlasso_x,2);
for k=1:1:kmax-1
    sol_mlasso_p(:,k) = (A*sol_mlasso_x(:,k)-b)/t(k);
end
time_mlasso_alg = toc;
disp(['Done. Total time = ', num2str(time_mlasso_alg), ' seconds.'])
disp(' ')


%%%%%%%%%%%%%%%%%%%%%%%%%
% FISTA + selection rule
%%%%%%%%%%%%%%%%%%%%%%%%%

sol_fista_x = zeros(n,kmax-1); sol_fista_p = zeros(m,kmax-1);
fistaIterations = zeros(1,kmax-1);
min_iters = 1; max_iters = 50000;

% Compute the L22 norm of the matrix A and tau parameter for FISTA
disp('Final. Running FISTA algorithm...')
tic
L22 = svds(A,1)^2;
time_fista_L22 = toc;
vecA2 = vecnorm(A,2);

% Compute some parameters and options for FISTA
tau = 1/L22;

% Run the FISTA solver and rescale the dual solution
tic

% k == 1
[sol_fista_x(:,1),sol_fista_p(:,1),fistaIterations(1)] = ...
        lasso_fista_solver(x0,full(-b),t(1),...
        A,b,tau,max_iters,tol_fista,min_iters,[],true);
sol_fista_p(:,1) = sol_fista_p(:,1)/t(1);

% 2 <= k <= kmax-1
for k=2:1:kmax-1
    % Selection rule
    Atimesp = A.'*sol_fista_p(:,k-1);
    ind = lasso_screening_rule(t(k)/t(k-1),sol_fista_p(:,k-1),vecA2,Atimesp);

    % Compute solution
    [sol_fista_x(:,k),sol_fista_p(:,k),fistaIterations(k)] = ...
        lasso_fista_solver(sol_fista_x(:,k-1),t(k-1)*sol_fista_p(:,k-1),t(k),...
        A,b,tau,max_iters,tol_fista,min_iters,ind,true);
    sol_fista_p(:,k) = sol_fista_p(:,k)/t(k);
end
time_fista_alg = toc;
time_fista_total = time_fista_alg + time_fista_L22;
disp(['Done. Total time = ', num2str(time_fista_total), ' seconds.'])
disp(' ')

accuracy_metrics
save(name+".mat",'t','t0','pathInfo','homotopyInfo','fistaIterations', ...
    'tol','tol_fista','min_iters','max_iters','tau','options','randomState', ...
    'matlabVersion','time_hlasso_alg','time_incl_alg','time_glmnet_alg_1', ...
    'time_fista_total','metrics', ...
    'time_mlasso_alg','tol_mlasso')
