classdef TestLassoDI < matlab.unittest.TestCase
    % Run with runtests('tests') from the repository root.
    properties (TestParameter)
        storage = struct('dense',@full,'sparse',@sparse)
    end

    methods (TestClassSetup)
        function useLocalSolvers(tc)
            import matlab.unittest.fixtures.PathFixture
            src = fullfile(fileparts(fileparts(mfilename('fullpath'))),'src');
            tc.applyFixture(PathFixture(src))
            tc.applyFixture(PathFixture(fullfile(src,'diff_inclusions')))
        end
    end

    methods (Test)
        function softThresholding(tc,storage)
            A = storage(eye(2));
            b = [2; -1];
            t = [3 2 1 0.5 0];
            expected = sign(b).*max(abs(b)-t,0);
            [X,P] = lasso_di_path(A,b,t);
            tc.verifyEqual(issparse(X),issparse(A))
            tc.checkSolution(A,b,t,X,P,expected)
            [x,p] = lasso_di(A,b,0.5,zeros(2,1));
            tc.checkSolution(A,b,0.5,x,p,expected(:,4))
        end

        function workCounts(tc,storage)
            A = storage(eye(2));
            b = [2; -1];
            % Starting at zero, the dual point hits two faces before stopping.
            [~,~,cold] = lasso_di(A,b,0,zeros(2,1));
            tc.verifyEqual([cold.updates cold.nnls cold.insertions],[2 3 2])

            % On the grid each column enters once and stays in the support.
            [~,~,info] = lasso_di_path(A,b,[2 1 0.5 0]);
            tc.verifyEqual([info.initial],[0 0 1 2])
            tc.verifyEqual([info.insertions],[0 1 1 0])
            tc.verifyEqual([info.deletions],zeros(1,4))
            tc.verifyEqual([info.lsq],[0 1 2 1])
            tc.verifyEqual([info.nnls],[info.updates]+1)
        end

        function correlatedColumns(tc,storage)
            A = storage([1 0 1; 0 1 1]);
            b = [3; 1];
            % Above t = 2, x3 = (4-t)/2. Below it, x3 = 1 and x1 = 2-t.
            t = [4 3 2 1 0];
            expected = [0 0 0 1 2; 0 0 0 0 0; 0 0.5 1 1 1];
            [X,P] = lasso_di_path(A,b,t);
            tc.checkSolution(A,b,t,X,P,expected)
            [Y,Q,knots,info] = lasso_di_homotopy(A,b);
            tc.verifyEqual(knots,[4 2 0],'AbsTol',1e-12)
            tc.verifyEqual(info.nnls,2)
            tc.checkSolution(A,b,knots,Y,Q,expected(:,[1 3 5]))
        end

        function supportChange(tc,storage)
            A = storage([1 0.75; 0 0.25]);
            b = [2; 1];
            % With both signs positive, x1 = 2*t-1 and x2 = 4*(1-t).
            % After x1 leaves, x2 = (1.75-t)/0.625 until x1 returns negative.
            t = [2 1 0.75 0.25 0];
            expected = [0 1 0.5 0 -1; 0 0 1 2.4 4];
            [X,P,info] = lasso_di_path(A,b,t);
            tc.checkSolution(A,b,t,X,P,expected)
            tc.verifyEqual(info(4).deletions,1)
            [Y,Q,knots] = lasso_di_homotopy(A,b);
            tc.verifyEqual(knots,[2 1 0.5 1/22 0],'AbsTol',1e-12)
            tc.checkSolution(A,b,knots,Y,Q,[0 1 0 0 -1; 0 0 2 30/11 4])
        end

        function nonuniqueCoefficients(tc,storage)
            % The fitted vector is unique even when the first two columns tie.
            A = storage([1 1 0; 0 0 1]);
            b = [2; -1];
            t = [2 0.5 0];
            [X,P] = lasso_di_path(A,b,t);
            tc.verifyEqual(full(A*X),[0 1.5 2; 0 -0.5 -1],'AbsTol',1e-12)
            tc.verifyLessThanOrEqual(kktError(A,b,t,X,P),1e-12)
        end

        function zeroData(tc,storage)
            A = storage(eye(2));
            [X,P,info] = lasso_di_path(A,zeros(2,1),[1 0]);
            tc.verifyEqual(full(X),zeros(2))
            tc.verifyEqual(P,zeros(2))
            tc.verifyEqual([info.lsq],[0 0])
            tc.verifyEmpty(info(2).certificate)
        end

        function infeasibleBasisPursuit(tc,storage)
            A = storage([1 0; 0 0]);
            b = [2; 1];
            [X,P,info] = lasso_di_path(A,b,[1 0]);
            tc.checkSolution(A,b,1,X,P,[1; 0])
            tc.verifyEmpty(info(1).certificate)
            d = info(2).certificate;
            tc.verifyEqual(A.'*d,zeros(2,1),'AbsTol',1e-12*norm(d))
            tc.verifyLessThan(b.'*d,0)
            [x,p,single] = lasso_di(A,b,0);
            tc.verifyEmpty(x)
            tc.verifyEmpty(p)
            tc.verifyEqual(single.certificate,d,'AbsTol',1e-12*norm(d))
            tc.verifyError(@() lasso_di(A,b,0),'lasso_di:Infeasible')
            tc.verifyError(@() lasso_di_path(A,b,[1 0]),'lasso_di:Infeasible')
        end

        function invalidStartsAndLimits(tc)
            A = eye(2);
            b = [2; -1];
            tc.verifyError(@() lasso_di(A,b,1,b),'lasso_di:InitialPoint')
            tc.verifyError(@() lasso_di_path(A,b,[1 1]),'lasso_di:Grid')
            tc.verifyError(@() lasso_di_path(A,b,[0 1]),'lasso_di:Grid')
            tc.verifyError(@() lasso_di_homotopy(A,b,2),'lasso_di:PointLimit')
        end

        function legacyOutputs(tc,storage)
            A = storage(eye(2));
            b = [2; -1];
            tol = 1e-8;
            suffix = '';
            if issparse(A), suffix = '_s'; end
            t = [2 1 0.5 0];
            p0 = -b/2;
            [X,P,info] = lasso_di_path(A,b,t,p0,tol);
            [x,p,n,l] = feval(['lasso_incl_regpath' suffix],A,b,p0,t,tol);
            tc.verifyEqual({x,p,n,l},{X,P,sum([info.nnls]),sum([info.lsq])})
            [Y,Q,knots,work] = lasso_di_homotopy(A,b,[],tol);
            [y,q,s,n,l] = feval(['lasso_incl_homotopy' suffix],A,b,[],tol);
            tc.verifyEqual({y,q,s,n,l},{Y,Q,knots,work.nnls,work.lsq})
            [x,p] = feval(['BP_incl_direct' suffix],A,b,p0,tol);
            tc.checkSolution(A,b,0,x,p,b)
            [x,p] = feval(['BP_incl_greedy' suffix],A,b,tol);
            tc.checkSolution(A,b,0,x,p,b)
        end

        function rejectPerturbedSolutions(tc)
            A = eye(2);
            b = [2; -1];
            p = [-1; 1];
            tc.verifyEqual(kktError(A,b,0,b,p),0)
            tc.verifyGreaterThan(kktError(A,b,0,b+0.01,p),1e-12)
            tc.verifyGreaterThan(kktError(A,b,0,b,-p),1e-12)
            tc.verifyGreaterThan(kktError(A,b,0,b,2*p),1e-12)
        end
    end

    methods (Access = private)
        function checkSolution(tc,A,b,t,X,P,expected)
            tc.assertSize(X,size(expected))
            tc.assertSize(P,[size(A,1) numel(t)])
            tc.verifyEqual(full(X),expected,'AbsTol',1e-12*max(1,norm(expected,Inf)))
            tc.verifyLessThanOrEqual(kktError(A,b,t,X,P),1e-12)
        end
    end
end

function err = kktError(A,b,t,X,P)
% The same conditions hold at t = 0, without dividing by t.
X = full(X);
residual = A*X-b-P.*t;
g = -A.'*P;
active = X ~= 0;
err = max([0; abs(residual(:))/max(1,norm(b,Inf)); ...
    abs(g(:))-1; abs(g(active)-sign(X(active)))]);
end
