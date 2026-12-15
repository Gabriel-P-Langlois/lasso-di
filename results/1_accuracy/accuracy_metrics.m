% Keep only the values needed for the accuracy plots and optimality checks.
% Both DI methods include t = 0. The comparisons use positive t only.
metrics = struct;
positive = find(t > 0);
reference = dual_obj_fun(sol_incl_p,t(positive),b);
metrics.alg1 = measure(A,b,t,positive,sol_incl_x,sol_incl_p,sol_incl_p,reference);
metrics.homotopy = measure(A,b,t,positive,[],sol_hlasso_p,sol_incl_p,reference);
metrics.glmnet = measure(A,b,t,positive,sol_glmnet_x,sol_glmnet_p,sol_incl_p,reference);
metrics.fista = measure(A,b,t,positive,sol_fista_x,sol_fista_p,sol_incl_p,reference);
if ~issparse(A)
    metrics.mlasso = measure(A,b,t,positive,sol_mlasso_x,sol_mlasso_p,sol_incl_p,reference);
end

function result = measure(A,b,t,positive,X,P,P1,reference)
value = dual_obj_fun(P,t(positive),b);
result.objective = abs(value-reference)./abs(reference);
result.dual = zeros(size(reference));
if ~isempty(X)
    result.support = zeros(size(reference));
    result.residual = 0;
    result.dualNorm = 0;
end
for k = positive
    result.dual(k) = norm(P(:,k)-P1(:,k),inf)/norm(P1(:,k),inf);
    if ~isempty(X)
        result.support(k) = nnz(X(:,k));
        result.residual = max(result.residual,norm(t(k)*P(:,k)-(A*X(:,k)-b),inf));
        result.dualNorm = max(result.dualNorm,norm(A.'*P(:,k),inf));
    end
end
end
