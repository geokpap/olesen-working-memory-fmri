function result=paired_intervals(visits_path,pairs_path,out,plan_path)
% Twelve observed MB change tests, with paired bootstrap intervals.
% Optional MAT must contain one-based fig3_draws in TP1-2 to TP4-5 order.
v=behavior_models.model_inputs.mb_visits(visits_path);
p=behavior_models.model_inputs.records(pairs_path,{'interval','subject','earlier_session','later_session'});
labels=["TP1-TP2","TP2-TP3","TP3-TP4","TP4-TP5"];
assert(all(ismember(p.interval,labels) & p.subject~="" & p.earlier_session~=p.later_session) && ...
    height(unique(p(:,{'interval','subject'})))==height(p),'Invalid or duplicate pair');
if nargin<4
    error('Pass the authorized original draw-plan path as argument 4, or explicitly pass "" for new bootstrap draws.');
end
if strlength(string(plan_path))>0
    P=load(plan_path,'fig3_draws'); plan=P.fig3_draws;
else
    plan={}; stream=RandStream('mt19937ar','Seed',20261104);
end
rows={};
for j=1:4
    m=sortrows(p(p.interval==labels(j),:),'subject'); N=height(m); assert(N>0,'Empty interval');
    if isempty(plan)
        draws=randi(stream,N,50000,N);
    else
        draws=double(plan{j});
        assert(isequal(size(draws),[50000 N]) && all(draws(:)>=1 & draws(:)<=N & draws(:)==fix(draws(:))),...
            'Supplied bootstrap plan does not match cohort. Explicitly pass "" to resample a new cohort.');
    end
    for c=["Control","WM3","WM5"]
        s=v(v.condition==c,{'subject','session','correct','n'});
        start=m(:,{'subject','earlier_session'}); start.Properties.VariableNames{2}='session';
        finish=m(:,{'subject','later_session'}); finish.Properties.VariableNames{2}='session';
        [ok,ia]=ismember(start,s(:,{'subject','session'}));
        [ok2,ib]=ismember(finish,s(:,{'subject','session'})); assert(all(ok & ok2),'Pair contains missing visit/condition');
        expected=6+6*(c=="Control");
        assert(all(s.n(ia)==expected & s.n(ib)==expected),'Exact count tests require equal complete visit denominators');
        r=behavior_models.paired_interval_stats(s.correct(ia),s.correct(ib),expected,draws,labels(j),c);
        rows{end+1}=r; %#ok<AGROW>
    end
end
result=struct2table(vertcat(rows{:})); result.holm_p=behavior_models.paired_likelihood.holm(result.p);
if ~isfolder(out), mkdir(out); end
writetable(result,fullfile(out,'paired_intervals.tsv'),'FileType','text','Delimiter','\t');
end

