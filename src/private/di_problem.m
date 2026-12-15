function [b, columnNorm] = di_problem(A,b,tol)
%DI_PROBLEM Check the data shared by the differential inclusion solvers.
validateattributes(A,{'double'},{'real','finite','2d','nonempty'},'','A')
validateattributes(b,{'double'},{'real','finite','column','nrows',size(A,1)},'','b')
validateattributes(tol,{'double'},{'real','scalar','positive','<',1},'','tol')
b = full(b);
columnNorm = full(vecnorm(A,2,1)).';
end
