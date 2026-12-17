function slopes=gain_statistics(decreases,C)
% Three primary HC3 slopes, six within-group fits, three interaction slopes.
% C is already bound to each row of decreases by the imaging/covariate join.
T=targets(); n=height(C); grp=string(C.group); mb=grp=="MB";
assert(n==39 && sum(mb)==22 && sum(grp=="ALL")==17 && isequal(size(decreases),[n 3]) && ...
    all(isfinite(decreases),'all'),'Expected complete 17/22 three-cluster dataset.');
y=double(C.gain_pp);base=double(C.baseline_pp);
assert(all(isfinite([y;base])) && all(base>=-1e-6 & base<=100+1e-6 & ...
    base+y>=-1e-6 & base+y<=100+1e-6),'Invalid WM5 accuracy.');
N=[ones(n,1),double(mb)]; names="group"; omit=strings(0,1);
for key=["baseline_pp","age","sex","mean_fd","change_fd"]
    if ~ismember(key,string(C.Properties.VariableNames)) || any(ismissing(C.(key)))
        assert(key~="baseline_pp",'Required baseline missing.');
        omit(end+1,1)=key+" (incomplete)";continue %#ok<AGROW>
    end
    if key=="sex"
        sx=lower(strip(string(C.sex)));
        if all(ismember(sx,["f","m","female","male"]))
            v=double(ismember(sx,["m","male"]));
        else
            assert(all(ismember(sx,["0","1","0.0","1.0"])),'Invalid sex coding.');v=double(ismember(sx,["1","1.0"]));
        end
    else
        v=asNumber(C.(key));assert(all(isfinite(v)),'Nonfinite covariate.');
    end
    v=center(v,mb);
    if rank([N v])<size(N,2)+1
        assert(key~="baseline_pp",'No independent within-group baseline variation.');
        omit(end+1,1)=key+" (redundant)";continue %#ok<AGROW>
    end
    N=[N v];names=names+", "+key; %#ok<AGROW>
end
omitted=strjoin(omit,", "); rows=struct([]);
for j=1:3
    x=center(decreases(:,j)/10,mb); design=[N x];
    parts(1)=row(T(j,:),"primary_pooled_within_group","ALL+MB",design,y,names,omitted,true);
    parts(2)=row(T(j,:),"descriptive_unadjusted_within_group","ALL",[ones(sum(~mb),1) x(~mb)],y(~mb),"intercept only","",false);
    parts(3)=row(T(j,:),"descriptive_unadjusted_within_group","MB",[ones(sum(mb),1) x(mb)],y(mb),"intercept only","",false);
    parts(4)=row(T(j,:),"exploratory_slope_difference","MB minus ALL",[design x.*mb],y,names+", PPI main effect",omitted,false);
    if isempty(rows),rows=parts;else,rows=[rows parts];end %#ok<AGROW>
end
slopes=struct2table(rows(:));
ix=find(slopes.model=="primary_pooled_within_group");
[p,order]=sort(slopes.p_two_sided_hc3(ix));
slopes.p_holm_three(ix(order))=min(1,cummax([3;2;1].*p));
end

function v=center(v,mb)
v=double(v);v(mb)=v(mb)-mean(v(mb));v(~mb)=v(~mb)-mean(v(~mb));
end

function r=row(t,model,g,X,y,adj,omit,primary)
n=size(X,1);
r=struct('region',t.region,'model',model,'group',g,'n',n,'adjustment',adj,'omitted_covariates',omit, ...
    'fit_status',"ok",'slope_pp_per_10_units',NaN,'se_hc3',NaN,'t_hc3',NaN,'df',NaN, ...
    'p_two_sided_hc3',NaN,'ci95_low',NaN,'ci95_high',NaN,'p_holm_three',NaN, ...
    'loo_slope_min',NaN,'loo_slope_max',NaN,'comparison',"MB34_vs_ALL",'ppi_seed',t.seed, ...
    'mask_defining_COPE',t.contrast,'mask_direction',"MB_gt_ALL",'mask_Z',2.3,'mask_voxels',t.count, ...
    'mask_peak_MNI_mm',strjoin(string(t.peak),","),'measured_COPE',6, ...
    'neural_predictor',"visit1_minus_visit2_WM5_recall_PPI", ...
    'outcome',"visit2_minus_visit1_WM5_accuracy_percentage_points", ...
    'interpretation',"exploratory_association_in_group_selected_clusters");
try
    [b,se,stat,df,pt,half,loo]=hc3Slope(X,y);
    r.slope_pp_per_10_units=b;r.se_hc3=se;r.t_hc3=stat;r.df=df;r.p_two_sided_hc3=pt;
    r.ci95_low=b-half;r.ci95_high=b+half;
    if primary,r.loo_slope_min=min(loo);r.loo_slope_max=max(loo);end
catch exc
    if primary,rethrow(exc);end
    r.fit_status=string(exc.message);
end
end
