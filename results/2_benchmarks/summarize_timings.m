% Section 7. Mean times in seconds and work counts for one run.
instances = [147,148,274,421,422,548,199,200,473,474];
times = zeros(numel(instances),6);
counts = zeros(numel(instances),14);
positiveUpdates = cell(numel(instances),1);
for i = 1:numel(instances)
    instance = instances(i);
    r = load(sprintf('timings_%d.mat',instance));
    f = load(sprintf('fista_%d.mat',instance));
    assert(isequal(f.t,r.t(1:end-1)) && r.t(end)==0,'Different timing grids.')
    assert(numel(r.pathTime)==5 && numel(f.fistaTime)==5 && all(isfinite(f.fistaTime)), ...
        'Expected five complete runs per instance.')
    % As in the original driver, charge the norm computation once across five runs.
    times(i,:) = [instance,(f.setupTime+sum(f.fistaTime))/5,mean(r.mlassoTime), ...
        mean(r.glmnetTime),mean(r.pathTime),mean(r.directTime)];
    work = r.pathInfo;
    updates = [work.updates];
    assert(numel(updates)==numel(r.t) && all(r.t(1:end-1)>0),'Invalid path counts.')
    positive = updates(1:end-1);
    positiveUpdates{i} = positive;
    counts(i,:) = [instance,numel(work),mean(updates),max(updates), ...
        sum([work.nnls]),sum([work.insertions]),sum([work.deletions]), ...
        updates(end),r.directInfo.updates,numel(positive),mean(positive), ...
        max(positive),nnz(positive==0),100*mean(positive==0)];
end
timings = array2table(times,'VariableNames', ...
    {'Instance','FISTA','MLasso','Glmnet','Path','DirectBP'});
iterations = array2table(counts,'VariableNames', ...
    {'Instance','Parameters','MeanUpdates','MaxUpdates','PathNNLS', ...
     'PathInsertions','PathDeletions','FinalBPUpdates','DirectBPUpdates', ...
     'PositiveParameters','PositiveMeanUpdates','PositiveMaxUpdates', ...
     'PositiveZeroUpdates','PositiveZeroPercent'});
disp(timings)
disp(iterations)
% Pool the positive grid points, since the two grid sizes differ.
pooled = [positiveUpdates{:}];
fprintf('Positive t: %d of %d points (%.2f%%) had zero updates. Mean %.4f, maximum %d.\n', ...
    nnz(pooled==0),numel(pooled),100*mean(pooled==0),mean(pooled),max(pooled))
