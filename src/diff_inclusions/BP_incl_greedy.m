function [x,p,count_NNLS,count_LSQ] = BP_incl_greedy(A,b,tol)
%BP_INCL_GREEDY Warm start Algorithm 1 with the legacy greedy projection.
% The preliminary unconstrained least-squares solves count toward the
% least-squares total. The NNLS count starts with the basis pursuit solve.
m = size(A,1);
t = norm(A.'*b,Inf);
p = zeros(m,1);
preliminary = 0;
if t > 0
    p = full(-b/t);
    c = full(A.'*p);
    % Each new independent boundary column raises the rank by one.
    for k = 1:m
        E = abs(c) >= 1-tol;
        B = A(:,E);
        rhs = -t*p;
        % Column signs do not change the unconstrained projection.
        d = B*lsqminnorm(B,rhs) - rhs;
        preliminary = preliminary + 1;
        h = full(A.'*d);
        moving = abs(h) > tol;
        if ~any(moving)
            break
        end
        delta = min((1-sign(h(moving)).*c(moving))./abs(h(moving)));
        if delta <= 0
            error('lasso_di:NoProgress','The greedy projection stalled.')
        end
        p = p + delta*d;
        c = c + delta*h;
        t = t/(1+t*delta);
    end
end
[x,p,count_NNLS,solves] = BP_incl_direct(A,b,p,tol);
count_LSQ = preliminary + solves;
end
