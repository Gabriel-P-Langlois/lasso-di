function [x,p,info] = lasso_di(A,b,t,p0,tol)
%LASSO_DI Solve one lasso or basis pursuit problem by Algorithm 1.
%   [x,p,info] = lasso_di(A,b,t) minimizes
%       norm(x,1) + norm(A*x-b)^2/(2*t)       for t > 0,
%       norm(x,1) subject to A*x = b          for t = 0.
%   A is a real double m-by-n matrix, dense or sparse. b is an m-vector.
%   The primal and dual columns satisfy A*x-b = t*p and norm(A'*p,Inf) <= 1
%   up to roundoff and the equicorrelation tolerance.
%
%   lasso_di(A,b,t,p0,tol) starts from a dual feasible p0. Use [] to
%   start at -b/norm(A'*b,Inf), or zero if the denominator vanishes.
%   The default tolerance is 1e-8. See lasso_di_path for the work counts.
%   For infeasible basis pursuit x and p are empty and info.certificate
%   holds the final direction d with A'*d approximately zero and b'*d < 0.
%   Without the third output, infeasibility raises an error.
%
%   See also LASSO_DI_PATH, LASSO_DI_HOMOTOPY.
if nargin < 4, p0 = []; end
if nargin < 5, tol = 1e-8; end
validateattributes(t,{'double'},{'scalar'},mfilename,'t')
[x,p,info] = lasso_di_path(A,b,t,p0,tol);
if nargout < 3 && ~isempty(info.certificate)
    error('lasso_di:Infeasible','Basis pursuit is infeasible. Request info for the certificate.')
end
end
