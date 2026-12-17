function S=summarize_fig2(inputDir,outDir,window,planPath)
%SUMMARIZE_FIG2 Recompute behavioral estimates and pointwise uncertainty for panels a-d.
% Optional planPath supplies explicit bootstrap indices; see GUIDE.md.
if nargin<3 || strlength(window)==0, window="MB34"; end
assert(nargin>=4 && strlength(string(planPath))>0, 'Pass the authorized original bootstrap plan as argument 4.');
plan=load(planPath); keys=["window","subject","group","visit","condition"];
C=loadRows(inputDir,'behavior_counts.tsv',window,keys,["visit","correct","n"]);
L=loadRows(inputDir,'participant_latency.tsv',window,keys,["visit","n","median_first_button_latency_s"]);
P=loadRows(inputDir,'participant_positions.tsv',window,[keys,"position"],["visit","position","accuracy_pct"]);
assert(all(C.correct>=0 & C.correct<=C.n & C.n>0),'Invalid trial counts.');
[Ck,order]=sortrows(C(:,cellstr(keys))); Ls=sortrows(L,cellstr(keys));
assert(isequal(Ck,Ls(:,cellstr(keys))) && isequal(C.n(order),Ls.n),'Latency and score rosters/counts differ.');
C.accuracy_pct=100*C.correct./C.n; conditions=["Control","WM3","WM5"]; groups=["ALL","MB"];
Arows=cell(4,6); Crows=cell(8,10); Drows=cell(32,6); ci=0; di=0;
means=cell(2,1); boots=cell(2,1); sizes=[numel(unique(C.subject(C.group=="ALL"))),numel(unique(C.subject(C.group=="MB")))];
for ig=1:2
    g=groups(ig); in=C(C.group==g,:); people=sort(unique(in.subject)); n=numel(people);
    assert(n>=2,'Each diagnosis requires at least two paired participants.');
    accuracy=pairedArray(in,people,conditions,'accuracy_pct');
    wm5=reshape(accuracy(:,3,:),n,2); base=mean(wm5,1);
    % Two-sided .975 Student t quantile, expressed via base MATLAB betaincinv.
    df=n-1; x=betaincinv(.05,df/2,.5); half=sqrt(df*(1-x)/x)*std(wm5,0,1)/sqrt(n);
    for v=1:2, Arows(2*(ig-1)+v,:)={g,v,n,base(v),base(v)-half(v),base(v)+half(v)}; end
    change=accuracy(:,:,2)-accuracy(:,:,1); means{ig}=mean(change,1);
    bDraws=indices(plan,"b",g,n,sizes); cDraws=indices(plan,"c",g,n,sizes);
    boots{ig}=bootMeans(change,bDraws);
    lat=pairedArray(L(L.group==g,:),people,conditions(2:3),'median_first_button_latency_s');
    for k=1:2
        cond=conditions(k+1);
        for v=1:2
            endpoints=[lat(:,k,v),accuracy(:,k+1,v)]; bound=interval95(bootMeans(endpoints,cDraws));
            ci=ci+1; Crows(ci,:)={g,cond,v,n,mean(endpoints(:,1)),bound(1,1),bound(2,1),mean(endpoints(:,2)),bound(1,2),bound(2,2)};
        end
        for j=1:str2double(extractAfter(cond,"WM"))
            values=pairedArray(P(P.group==g & P.condition==cond & P.position==j,:),people,cond,'accuracy_pct');
            for v=1:2, di=di+1; Drows(di,:)={g,cond,v,j,n,mean(values(:,1,v))}; end
        end
    end
end
change=means{1}-means{2}; limits=interval95(boots{1}-boots{2});
S.a=cell2table(Arows,'VariableNames',{'group','visit','n','mean_pct','ci_low_pct','ci_high_pct'});
S.b=table(conditions.',change.',limits(1,:).',limits(2,:).','VariableNames',{'condition','difference_pp','ci_low_pp','ci_high_pp'});
S.c=cell2table(Crows,'VariableNames',{'group','condition','visit','n','mean_latency_s','ci_low_s','ci_high_s','mean_pct','ci_low_pct','ci_high_pct'});
S.d=cell2table(Drows,'VariableNames',{'group','condition','visit','position','n','mean_pct'});
if ~isfolder(outDir), mkdir(outDir); end
for name=["a","b","c","d"], writeTsv(S.(name),fullfile(outDir,"panel_"+name+".tsv")); end
end

function T=loadRows(dir,name,window,keys,numeric)
T=readTsvText(fullfile(dir,name),unique([keys,numeric])); T=T(T.window==window,:);
for key=numeric, T.(key)=str2double(T.(key)); end
assert(~isempty(T) && height(unique(T(:,cellstr(keys))))==height(T),'Missing or duplicate observations.');
end

function X=pairedArray(T,people,conditions,value)
X=NaN(numel(people),numel(conditions),2);
for c=1:numel(conditions)
    for v=1:2
        R=T(T.condition==conditions(c) & T.visit==v,:); [present,index]=ismember(people,R.subject);
        assert(all(present) && height(R)==numel(people),'Incomplete participant data.');
        X(:,c,v)=R.(value)(index);
    end
end
assert(all(isfinite(X(:))),'Nonfinite participant endpoint.');
end

function M=indices(plan,panel,group,n,sizes)
key=panel+"_"+group;
if ~isfield(plan,key)
    assert(isequal(sizes,[17,21]) || isequal(sizes,[17,22]),'A custom resampling plan is required for this pair of cohort sizes.');
    if panel=="c", key="c_n"+string(n); else, key="b_"+lower(group)+string(n); end
end
assert(isfield(plan,key),'Missing resample plan matrix %s.',key); M=plan.(key);
assert(isequal(size(M),[50000,n]) && all(M(:)>=1 & M(:)<=n & M(:)==fix(M(:))),'Invalid one-based bootstrap indices.');
end

