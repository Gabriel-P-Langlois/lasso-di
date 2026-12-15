classdef TestFista < matlab.unittest.TestCase
    methods (TestClassSetup)
        function useLocalSolver(tc)
            root = fileparts(fileparts(mfilename('fullpath')));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'src','fista')))
        end
    end

    methods (Test)
        function restoreScreenedVariable(tc)
            A = speye(2);
            b = [0.5;2];
            x0 = zeros(2,1);
            tc.verifyEqual(lasso_fista_solver(x0,-b,2,A,b,1,20,1e-8,1),x0)
            % The restricted optimum at zero violates the second KKT condition.
            [x,p] = lasso_fista_solver(x0,-b,1,A,b,1,20,1e-8,1,[true;false]);
            tc.verifyEqual(x,[0;1])
            tc.verifyEqual(p,A*x-b)
        end

        function warmStartAndRestart(tc)
            a = [3;1;0.5];
            A = diag(a);
            b = [1.5;-2;0.25];
            t = 1;
            previous = 1.05;
            tau = 1/max(a)^2;
            soft = @(u,s) sign(u).*max(abs(u)-s,0);
            exact = @(s) soft(a.*b,s)./a.^2;
            x0 = exact(previous);
            p0 = A*x0-b;
            ind = lasso_screening_rule(t/previous,p0/previous,vecnorm(A,2),A.'*(p0/previous));
            tc.verifyEqual(ind,[true;true;false])

            % Check the full proximal fixed point independently of the solver.
            err = @(x) norm(x-soft(x-A.'*(A*x-b),t),inf)/t;
            first = soft(x0-tau*(A.'*p0),tau*t);
            tc.verifyGreaterThan(err(first),1e-8)
            tc.verifyGreaterThan(err(exact(t)+[0;1e-4;0]),1e-8)
            for tol = [1e-8 1e-10]
                for restart = [false true]
                    [x,p,k,resets] = lasso_fista_solver(x0,p0,t,A,b,tau,500,tol,1,ind,restart);
                    tc.verifyGreaterThan(k,2)
                    tc.verifyLessThan(k,500)
                    tc.verifyEqual(resets>0,restart)
                    tc.verifyEqual(x,exact(t),'AbsTol',2*tol)
                    tc.verifyEqual(p,A*x-b,'AbsTol',1e-14)
                    tc.verifyLessThanOrEqual(err(x),tol)
                end
            end
        end
    end
end
