function reproduce_results
%REPRODUCE_RESULTS Run the numerical experiments in Section 6.
% From the repository root, enter reproduce_results once in MATLAB.
% Requires MATLAB lasso and a compatible glmnetMex binary.
% The four accuracy runs write MAT files in results/1_accuracy and PDFs in results/figures.
% The timing runs write MAT files and CSV tables in results/2_benchmarks.
% In timings_<instance>.mat, pathInfo(k) records Algorithm 1's work at t(k).
% directInfo records the separate basis pursuit solve from the initial point.

root = fileparts(mfilename('fullpath'));
addpath(fullfile(root,'src'),fullfile(root,'src','fista'), ...
    fullfile(root,'src','utils'),fullfile(root,'external','glmnet-matlab-master'))
accuracy = fullfile(root,'results','1_accuracy');
benchmarks = fullfile(root,'results','2_benchmarks');
logFile = fullfile(root,'results','reproduce_results.log');
diary(logFile)
closeLog = onCleanup(@() diary('off'));
fprintf('\nSection 6 experiments started at %s\n',string(datetime('now')))

% Plot each case from the file just saved by its driver.
cases = ["dense_spear548_1_2","dense_spear548_2_2", ...
         "sparse_spear474_1_2","sparse_spear474_2_2"];
figuresOK = false(size(cases));
for k = 1:numel(cases)
    stem = cases(k);
    if runStep(accuracy,"run_"+stem+".m","")
        plotScript = "summarize_"+extractBefore(stem,"_")+".m";
        figuresOK(k) = runStep(accuracy,plotScript,stem);
    end
end

% Each timing driver already performs five repetitions per dataset.
pathsOK = runStep(benchmarks,"run_timings_1_3.m","");
fistaOK = runStep(benchmarks,"run_timings_3_3.m","");
tablesOK = pathsOK && fistaOK && runStep(benchmarks,"summarize_timings.m","");
assert(all(figuresOK) && tablesOK,'Some experiments failed. See %s.',logFile)
disp('Section 6 figures, timings and iteration counts saved.')
end

function ok = runStep(folder,script,name) %#ok<INUSD>
% Each script gets a fresh workspace. The plotting scripts read name.
fprintf('START %s\n',script)
try
    run(fullfile(folder,script))
    if script == "summarize_timings.m"
        writetable(timings,fullfile(folder,'timings.csv'))
        writetable(iterations,fullfile(folder,'iterations.csv'))
    end
    ok = true;
    fprintf('FINISHED %s\n',script)
catch ex
    ok = false;
    fprintf('FAILED %s\n%s\n',script,getReport(ex,'extended','hyperlinks','off'))
end
end
