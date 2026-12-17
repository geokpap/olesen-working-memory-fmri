function result=paired_models(accuracy,covariates,out)
% Fit and validate the two-window diagnosis by assessment binomial models.
cohorts=behavior_models.model_inputs.paired_inputs(accuracy,covariates);
rows={}; omnibus={}; checks={};
basic=[]; wm5=[]; sens=[];
for w=["MB34","MB12"]
    people=cohorts.(char(w));
    for c=["WM5","WM3","Control"]
        m=behavior_models.paired_likelihood.dataset(people,c,"base",80);
        fit=behavior_models.paired_likelihood.fit(m);
        s=behavior_models.paired_likelihood.serial(fit);
        s.comparison=w; s.condition=c; s.n=height(people);
        rows{end+1}=s; basic(end+1)=numel(rows); %#ok<AGROW>
        if c=="WM5", wm5(end+1)=numel(rows); end %#ok<AGROW>
        fine=behavior_models.paired_likelihood.fit(behavior_models.paired_likelihood.dataset(people,c,"base",120),fit.theta);
        ch=struct('comparison',w,'condition',c,'q80_to_120_beta_max_difference',max(abs(fit.theta-fine.theta)),...
            'q80_to_120_SE_max_difference',max(abs(fit.se-fine.se)));
        if w=="MB34" && c=="WM5"
            [ch.independent_adaptive_integration_loglik_abs_difference,...
                ch.analytical_vs_finite_difference_Hessian_max_abs_difference]=check_primary(m,fit);
        end
        checks{end+1}=ch; %#ok<AGROW>
    end
    for label=["exclude4","interval","age_sex_interval","age_sex_interval_motion"]
        sample=people; kind=label;
        if label=="exclude4", sample=people(~(people.group=="MB" & people.protocol=="COGTRN"),:); kind="base"; end
        fit=behavior_models.paired_likelihood.fit(behavior_models.paired_likelihood.dataset(sample,"WM5",kind,80));
        s=behavior_models.paired_likelihood.serial(fit);
        s.comparison=w; s.condition="WM5"; s.sensitivity=label; s.n=height(sample);
        rows{end+1}=s; sens(end+1)=numel(rows); %#ok<AGROW>
    end
    s=compare_conditions(people,80); s.comparison=w; s.n=height(people); omnibus{end+1}=s; %#ok<AGROW>
    fine=compare_conditions(people,160);
    checks{end+1}=struct('comparison',w,'omnibus_LR_at_80',s.LR_chisq,...
        'omnibus_LR_at_160',fine.LR_chisq); %#ok<AGROW>
end
rows=adjust(rows,wm5,'p_Wald','p_Holm_two_WM5_comparisons');
rows=adjust(rows,basic,'p_Wald','p_Holm_all_six_conditions_and_comparisons');
rows=adjust(rows,sens,'p_Wald','p_Holm_eight_sensitivity_models');
omnibus=adjust(omnibus,1:numel(omnibus),'p_LR','p_Holm_two_load_tests');
result=struct('results',{rows},'load_tests',{omnibus},'validation',{checks});
behavior_models.model_inputs.write_json(fullfile(out,'BEHAVIOR_MODELS.json'),result);
end

function t=compare_conditions(people,q)
full=behavior_models.paired_likelihood.fit(behavior_models.paired_likelihood.load_dataset(people,true,q));
red=behavior_models.paired_likelihood.fit(behavior_models.paired_likelihood.load_dataset(people,false,q));
lr=2*(full.loglik-red.loglik);
t=struct('LR_chisq',lr,'df',2,'p_LR',gammainc(max(lr,0)/2,1,'upper'),...
    'WM5_vs_Control_interaction',behavior_models.paired_likelihood.serial(full,12));
end

function rows=adjust(rows,indices,old,new)
p=cellfun(@(s)s.(old),rows(indices)); a=behavior_models.paired_likelihood.holm(p);
for j=1:numel(indices), rows{indices(j)}.(new)=a(j); end
end

function [likerr,herr]=check_primary(m,fit)
theta=fit.theta; sigma=exp(theta(end)); val=0; h=1e-4; count=numel(theta);
for i=1:size(m.S,1)
    selected=m.id==i; eta=m.X(selected,:)*theta(1:end-1); y=m.y(selected); n=m.n(selected);
    density=@(v)arrayfun(@(u)exp(sum(y.*(eta+u)-n.*(max(eta+u,0)+log1p(exp(-abs(eta+u)))))-.5*(u/sigma).^2)/(sqrt(2*pi)*sigma),v);
    val=val+log(integral(density,-Inf,Inf,'AbsTol',1e-12,'RelTol',1e-10))+sum(m.C(selected));
end
likerr=abs(val-fit.loglik); [~,~,H]=behavior_models.paired_likelihood.evaluate(m,theta); T=zeros(count);
for j=1:count
    step=zeros(count,1); step(j)=h;
    [~,a]=behavior_models.paired_likelihood.evaluate(m,theta+step);
    [~,b]=behavior_models.paired_likelihood.evaluate(m,theta-step);
    T(:,j)=(a-b)/(2*h);
end
herr=max(abs(T(:)-H(:)));
end
