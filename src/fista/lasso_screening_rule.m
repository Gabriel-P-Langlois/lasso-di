function ind = lasso_screening_rule(ratio,p,vecA2,Atimesp)
% lasso_screening_rule      Selects the columns retained for the next FISTA solve.
%                           This uses an improved version of the LASSO
%                           screening rule from Eq. 7 of the paper "Strong 
%                           rules for  discarding predictors in lasso-type 
%                           problems" by Tibshirani et al. (2012).
%
%                           Note: The selection rule is adjusted to the
%                           problem min_x ||x||_1 + ||Ax-b||_2^2/(2*t).
%
%   Input
%       ratio   -   ratio of tnext/t positive hyperparameters
%       p       -   m dimensional col vector. Previous dual solution at
%                   parameter t.
%       vecA2   -   1 by n vector vecnorm(A,2)
%       Atimesp -   A.'*p;
%
%   Output
%       ind     -   Logical column vector. True retains the column, and
%                   false screens it out. Retained coefficients may have
%                   either sign or be zero.


% Compute the lhs and rhs of the criterion and compare them.
lhs = abs(Atimesp) - 1e-08;   
tmp2 = norm(p)*(1-ratio)/ratio;
rhs = ratio*ratio * (1- vecA2*tmp2);
    
ind = lhs >= rhs.';
end