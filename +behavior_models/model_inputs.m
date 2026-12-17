classdef model_inputs
% String-preserving readers for pseudonymous, tab-separated study records.
methods (Static)
    function t = records(path, required)
        opts = detectImportOptions(path,'FileType','text','Delimiter','\t','VariableNamingRule','preserve');
        assert(all(ismember(required,opts.VariableNames)),'Missing required columns in %s',path);
        opts = setvartype(opts,opts.VariableNames,'string');
        t = readtable(path,opts);
        for i=1:width(t)
            name = t.Properties.VariableNames{i};
            t.(name)(ismissing(t.(name))) = "";
        end
    end
    function t = counts(t)
        t.correct=str2double(t.correct); t.n=str2double(t.n);
        assert(all(isfinite(t.correct) & isfinite(t.n) & t.correct==fix(t.correct) & ...
            t.n==fix(t.n) & t.correct>=0 & t.correct<=t.n & t.n>=1),'Invalid binomial count');
    end
    function cohorts = paired_inputs(accuracy,covariates)
        c=behavior_models.model_inputs.records(covariates,{'window','subject','protocol','sex','age','interval_days','mean_FD','FD_change'});
        assert(height(unique(c(:,{'window','subject'})))==height(c) && all(c.subject~="" & ...
            ismember(c.window,["MB34","MB12"]) & ismember(c.sex,["F","M"]) & ...
            ismember(c.protocol,["SJMB12","COGTRN"])),'Invalid or duplicate covariate record');
        cols={'age','interval_days','mean_FD','FD_change'};
        for j=1:numel(cols)
            c.(cols{j})=str2double(c.(cols{j})); assert(all(isfinite(c.(cols{j}))),'Missing covariate');
        end
        t=behavior_models.model_inputs.records(accuracy,{'window','subject','group','visit','condition','correct','n'});
        t=behavior_models.model_inputs.counts(t);
        assert(all(ismember(t.group,["ALL","MB"]) & ismember(t.visit,["1","2"]) & ...
            ismember(t.condition,["Control","WM3","WM5"])),'Invalid diagnosis, visit or condition');
        assert(height(unique(t(:,{'window','subject','visit','condition'})))==height(t),'Duplicate count');
        assert(height(t)==6*height(c),'Expected six measurements per participant/window');
        c=sortrows(c,{'window','subject'});
        c.group=strings(height(c),1);
        for cond=["Control","WM3","WM5"]
            for v=1:2
                key=char(cond+"_D"+string(v));
                c.([key '_correct'])=zeros(height(c),1); c.([key '_n'])=zeros(height(c),1);
            end
        end
        for i=1:height(c)
            rows=t(t.window==c.window(i) & t.subject==c.subject(i),:);
            assert(height(rows)==6 && numel(unique(rows.group))==1,'Unmatched or incomplete participant/window');
            c.group(i)=rows.group(1);
            for j=1:6
                key=char(rows.condition(j)+"_D"+rows.visit(j));
                c.([key '_correct'])(i,1)=rows.correct(j);
                c.([key '_n'])(i,1)=rows.n(j);
            end
        end
        for w=["MB34","MB12"]
            group=c(c.window==w,:);
            assert(numel(unique(group.group))==2,'Each window requires both diagnoses');
            cohorts.(char(w))=group;
        end
    end
    function t = mb_visits(path)
        t=behavior_models.model_inputs.records(path,{'subject','session','condition','tp','joint_eligible','correct','n'});
        assert(all(t.subject~="" & t.session~="" & ismember(t.condition,["Control","WM3","WM5"]) & ...
            ismember(t.joint_eligible,["0","1"]) & ismember(t.tp,["","1","2","3","4","5"]) & ...
            (t.joint_eligible=="0" | t.tp~="")),'Invalid visit metadata');
        assert(height(unique(t(:,{'subject','session','condition'})))==height(t),'Duplicate visit-condition');
        uniqueCount=height(unique(t(:,{'subject','session'})));
        assert(uniqueCount==height(unique(t(:,{'subject','session','tp','joint_eligible'}))),'Inconsistent visit metadata');
        t=behavior_models.model_inputs.counts(t);
        t.tp=str2double(t.tp);
        t.joint_eligible=t.joint_eligible=="1";
    end
    function write_json(path,data)
        folder=fileparts(path); if ~isempty(folder) && ~isfolder(folder), mkdir(folder); end
        fid=fopen(path,'wt','n','UTF-8'); assert(fid>=0,'Cannot open %s',path);
        closeFile=onCleanup(@()fclose(fid));
        fprintf(fid,'%s\n',jsonencode(data,'PrettyPrint',true));
    end
    function q=percentiles(x)
        % NumPy linear percentile (Hyndman-Fan type 7), observations in rows.
        assert(~isempty(x),'Empty bootstrap sample');
        s=sort(x,1); h=1+(size(s,1)-1)*[.025;.975]; k=floor(h);
        q=s(k,:)+(h-k).*(s(ceil(h),:)-s(k,:));
    end
end
end
