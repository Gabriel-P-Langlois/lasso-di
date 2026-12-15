% Section 7. FISTA with the selection rule.
%% Initialization
% Tolerance levels
tol_fista = 1e-08;

inst_dense = [147,148,274,421,422,548];
inst_sparse = [199,200,473,474];
inst = [inst_dense,inst_sparse];
repeat = 5;
matlabVersion = version;
str = './../../data/l1_testset_data/spear_inst_';

% Run the timings for FISTA + Selection rule
disp('Running timings and counts for each instance...')
for i=1:1:length(inst)
    data_file = strcat(str, num2str(inst(i)), '.mat');
    instance = inst(i);
    randomState = rng;
    load(data_file,'A','b')
    [m,n] = size(A);

    % Calculate the smallest hyperparameter for which we have the trivial
    % primal solution (zero) and dual solution
    t0 = norm(A.'*b,inf);
    x0 = zeros(n,1);
    data_is_sparse = issparse(A);

    % Generate desired grid of hyperparameters
    if(data_is_sparse)
        t = t0 * logspace(0,-4,m/8);
    else
        t = t0 * logspace(0,-4,m/2);
    end
    kmax = length(t);

    % Invoke FISTA
    tic
    L22 = svds(A,1)^2;
    tau = 1/L22;
    setupTime = toc;
    fistaTime = nan(repeat,1);
    fistaIterations = zeros(repeat,kmax);
    vecA2 = vecnorm(A,2);

    for j=1:1:repeat
        sol_fista_x = zeros(n,kmax);
        sol_fista_p = zeros(m,kmax);
        max_iters = 50000;
        min_iters = 1;

        % Run the FISTA solver and rescale the dual solution
        tic

        % k == 1
        [sol_fista_x(:,1),sol_fista_p(:,1),fistaIterations(j,1)] = ...
                lasso_fista_solver(x0,full(-b),t(1),...
                A,b,tau,max_iters,tol_fista,min_iters,[],true);
        sol_fista_p(:,1) = sol_fista_p(:,1)/t(1);

        % 2 <= k <= kmax
        for k=2:1:kmax
            % Selection rule
            Atimesp = A.'*sol_fista_p(:,k-1);
            ind = lasso_screening_rule(t(k)/t(k-1),sol_fista_p(:,k-1),vecA2,Atimesp);

            % Compute solution
            [sol_fista_x(:,k),sol_fista_p(:,k),fistaIterations(j,k)] = ...
                lasso_fista_solver(sol_fista_x(:,k-1),t(k-1)*sol_fista_p(:,k-1),t(k),...
                A,b,tau,max_iters,tol_fista,min_iters,ind,true);
            sol_fista_p(:,k) = sol_fista_p(:,k)/t(k);
        end
        fistaTime(j) = toc;
        save(sprintf('fista_%d.mat',instance),'instance','t','tau','tol_fista', ...
            'min_iters','max_iters','randomState','matlabVersion','setupTime', ...
            'fistaTime','fistaIterations')
    end
end
