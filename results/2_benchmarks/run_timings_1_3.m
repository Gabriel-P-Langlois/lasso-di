% Section 6. Regularization paths and direct basis pursuit.
%% Initialization
% Options for the inclusions solvers
tol = 1e-08;

% Options for GLMNET
options = glmnetSet;
options.alpha = 1;
options.intr = false;
options.maxit = 10^8;
options.standardize = false;
options.thresh = 1e-13;

% Options for MATLAB's LASSO
tol_mlasso = 1e-08;

% Options for the timings
inst_dense = [147,148,274,421,422,548];
inst_sparse = [199,200,473,474];
inst = [inst_dense,inst_sparse];
repeat = 5;
matlabVersion = version;

str = './../../data/l1_testset_data/spear_inst_';

% Run the timings
disp('Running timings and counts for each instance...')
for i=1:1:length(inst)

    instance = inst(i);
    randomState = rng;
    load(strcat(str,num2str(instance),'.mat'),'A','b','x')
    m = size(A,1);
    t0 = norm(A.'*b,inf);
    p0 = -b/t0;
    if issparse(A)
        t = t0 * [logspace(0,-4,m/8),0];
    else
        t = t0 * [logspace(0,-4,m/2),0];
    end
    options.lambda = t(1:end-1);

    % Each row records one repetition, in seconds. Skip mlasso for sparse A.
    pathTime = zeros(repeat,1);
    directTime = zeros(repeat,1);
    glmnetTime = zeros(repeat,1);
    mlassoTime = nan(repeat,1);
    for j = 1:repeat
        tic
        [X,P,pathInfo] = lasso_di_path(A,b,t,p0,tol);
        pathTime(j) = toc;

        tic
        [xBP,~,directInfo] = lasso_di(A,b,0,p0,tol);
        directTime(j) = toc;
        assert(isempty(pathInfo(end).certificate) && isempty(directInfo.certificate))
        pathError = norm(X(:,end)-x(:),inf);
        directError = norm(xBP-x(:),inf);

        % Include the conversion to dual solutions in both comparison times.
        tic
        fit = glmnet(sqrt(m)*A,sqrt(m)*b,'gaussian',options);
        glmnetP = zeros(m,numel(options.lambda));
        for k = 1:numel(options.lambda)
            glmnetP(:,k) = (A*fit.beta(:,k)-b)/t(k);
        end
        glmnetTime(j) = toc;

        if ~issparse(A)
            tic
            mlassoX = lasso(sqrt(m)*A,sqrt(m)*b,'Lambda',options.lambda, ...
                'Intercept',false,'Standardize',false,'RelTol',tol_mlasso);
            mlassoX = flip(mlassoX,2);
            mlassoP = zeros(m,numel(options.lambda));
            for k = 1:numel(options.lambda)
                mlassoP(:,k) = (A*mlassoX(:,k)-b)/t(k);
            end
            mlassoTime(j) = toc;
        end
    end
    % The deterministic work counts describe one path and one direct solve.
    glmnetError = vecnorm(glmnetP-P(:,1:end-1),inf)./vecnorm(P(:,1:end-1),inf);
    save(sprintf('timings_%d.mat',instance),'instance','t','tol','options', ...
        'tol_mlasso','randomState','matlabVersion','pathTime','directTime', ...
        'glmnetTime','mlassoTime','pathInfo','directInfo','pathError', ...
        'directError','glmnetError')
end
