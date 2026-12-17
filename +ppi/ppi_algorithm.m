function X=ppi_algorithm(design,seedSignal)
% Six canonical task columns, standardized seed, six task products, then nuisance.
D=double(design); s=double(seedSignal(:));
assert(size(D,2)>=6 && numel(s)==size(D,1) && all(isfinite(D(:))) && all(isfinite(s)) && std(s,1)>1e-10, ...
    'PPI needs six finite task columns and a nonconstant matching seed series.');
s=(s-mean(s))/std(s,1);    % Population SD matches NumPy's ddof=0.
task=D(:,1:6); midrange=(max(task,[],1)+min(task,[],1))/2;
X=[task,s,(task-midrange).*s,D(:,7:end)];
X=X-mean(X,1);
end
