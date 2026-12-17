function result=longitudinal_mb(visits_path,out,reps,workers,plan_path)
% Clinical TP1-TP5 random-intercept models and a two-mode WM5 parametric bootstrap.
if nargin<3, reps=999; end
if nargin<4, workers=1; end
assert(all([reps workers]>=1 & [reps workers]==fix([reps workers])),'Positive integral replicate/worker counts required');
t=behavior_models.model_inputs.mb_visits(visits_path); t=sortrows(t(t.joint_eligible,:),{'subject','tp','session'});
assert(height(unique(t(:,{'subject','tp'})))==height(unique(t(:,{'subject','tp','session'}))),'Duplicate eligible clinical timepoint');
for c=["WM5","WM3","Control"]
    a=t(t.condition==c,:); assert(isequal(unique(a.tp),(1:5)'),'Each condition requires all five timepoints');
    [~,~,id]=unique(a.subject);
    fitted=struct();
    for family=["binomial","betabinomial"]
        m=behavior_models.timepoint_likelihood.model(id,a.tp,a.correct,a.n,family,161,false);
        fit=behavior_models.timepoint_likelihood.fit(m);
        fine=behavior_models.timepoint_likelihood.model(id,a.tp,a.correct,a.n,family,201,false);
        f2=behavior_models.timepoint_likelihood.fit(fine,fit.theta,false);
        err=abs(fit.value-f2.value); perr=max(abs(behavior_models.timepoint_likelihood.marginal(m,fit.theta)-...
            behavior_models.timepoint_likelihood.marginal(fine,f2.theta)));
        assert(err<=1e-5 && perr<=1e-5,'Quadrature stability check failed for %s',family);
        s=behavior_models.timepoint_likelihood.summary_fit(fine,f2); s.quadrature_161_vs_201_loglik_difference=err;
        fitted.(char(family))=s;
    end
    chosen='binomial'; if fitted.betabinomial.AIC+2<fitted.binomial.AIC, chosen='betabinomial'; end
    fitted.reported_family=chosen; result.(char(c))=fitted;
    if c=="WM5"
        full=behavior_models.timepoint_likelihood.model(id,a.tp,a.correct,a.n,chosen,201,false);
        count=accumarray(a.tp,1,[5 1]); bytime=containers.Map(cellstr(string(1:5)),num2cell(count'));
        population=struct('participants',numel(unique(id)),'sessions',height(a),'counts_by_TP',bytime);
    end
end
chosen=result.WM5.reported_family; selected=result.WM5.(chosen);
% The supplied draw plan stores independent deviates, never study observations.
if nargin<5
    plan_path="";
    if strcmp(chosen,'binomial') && size(full.S,1)==37 && numel(full.y)==108 && all(full.n==6) && reps<=999
        error('Pass the authorized original draw-plan path as argument 5, or explicitly pass "" for newly seeded draws.');
    end
end
plan=[];
if strlength(string(plan_path))>0
    plan=load(plan_path,'normal_draws','uniform_draws');
    assert(strcmp(chosen,'binomial') && all(full.n==6) && ...
        size(plan.normal_draws,1)>=reps && size(plan.normal_draws,2)==size(full.S,1) && size(plan.normal_draws,3)==2 && ...
        size(plan.uniform_draws,1)>=reps && size(plan.uniform_draws,2)==numel(full.y) && size(plan.uniform_draws,3)==2,...
        'Random-draw plan must match the two-mode, six-trial binomial design');
end
records=cell(2*reps,1);
if workers==1
    for i=1:2*reps, records{i}=replicate(i,reps,full,selected,plan); end
else
    parfor (i=1:2*reps,workers), records{i}=replicate(i,reps,full,selected,plan); end
end
nulls=records(1:reps); nulls=nulls(cellfun(@(r)r.ok,nulls));
alternatives=records(reps+1:end); alternatives=alternatives(cellfun(@(r)r.ok,alternatives));
assert(min(numel(nulls),numel(alternatives))>=.95*reps,'Too many unsuccessful simulations');
lr=cellfun(@(r)r.LR,nulls); v=cellfun(@(r)r.marginal(:)',alternatives,'UniformOutput',false); fullEst=vertcat(v{:});
selected.bootstrap_reps_requested_per_mode=reps; selected.bootstrap_null_successful=numel(lr);
selected.bootstrap_full_successful=size(fullEst,1);
selected.omnibus_bootstrap_p=(1+sum(lr>=selected.omnibus_LR))/(1+numel(lr));
selected.bootstrap_accuracy_CI95_pp=behavior_models.model_inputs.percentiles(fullEst)';
for j=1:numel(selected.adjacent_contrasts)
    selected.adjacent_contrasts{j}.bootstrap_CI95_pp=behavior_models.model_inputs.percentiles(fullEst(:,j+1)-fullEst(:,j));
end
result.WM5.(chosen)=selected;
behavior_models.model_inputs.write_json(fullfile(out,'longitudinal_results_v2.json'),result);
behavior_models.model_inputs.write_json(fullfile(out,'analysis_population.json'),population);
behavior_models.model_inputs.write_json(fullfile(out,'bootstrap_records.json'),records);
end

function r=replicate(i,n,m,s,plan)
if i<=n, mode='null'; seed=20261102+i-1; else, mode='full'; seed=20261102+100000+i-n-1; end
z=[]; u=[];
if ~isempty(plan)
    j=1+mod(i-1,n); k=1+(i>n);
    z=reshape(plan.normal_draws(j,:,k),[],1); u=reshape(plan.uniform_draws(j,:,k),[],1);
end
r=behavior_models.timepoint_likelihood.boot_worker(mode,seed,m,s,z,u);
end
