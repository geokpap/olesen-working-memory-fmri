function summary = table_s1(countsPath, covariatesPath, outPath)
% Paired cohort characteristics in the order used by Supplementary Table 1.
% Inputs are behavior_counts.tsv and the paired_models.py covariate table.
opts = detectImportOptions(countsPath,'FileType','text','Delimiter','\t');
opts = setvartype(opts,{'subject','group','window'},'string');
counts = readtable(countsPath,opts);
opts = detectImportOptions(covariatesPath,'FileType','text','Delimiter','\t');
opts = setvartype(opts,{'subject','window','sex','protocol'},'string');
covariates = readtable(covariatesPath,opts);
members = unique(counts(:,{'subject','group','window'}),'rows');
assert(height(unique(covariates(:,{'subject','window'}),'rows'))==height(covariates),'Duplicate covariate records.');
inputs = innerjoin(members,covariates,'Keys',{'subject','window'});
assert(height(inputs)==height(members),'At least one roster entry has no covariate row.');
windows = ["MB34","MB34","MB12"];
diagnoses = ["ALL","MB","MB"];
labels = ["ALL","MB_intervention","MB_first_two"];
for k = 1:3
    t = inputs(inputs.window==windows(k) & inputs.group==diagnoses(k),:);
    assert(~isempty(t) && all(ismember(t.sex,["F","M"])),'Missing group or recorded sex.');
    assert(all(isfinite([t.age; t.interval_days; t.mean_FD])),'A required numeric covariate is missing.');
    n = height(t);
    values(k,:) = [n,mean(t.age),std(t.age,0),sum(t.sex=="F"),sum(t.sex=="M"), ...
        mean(t.interval_days),std(t.interval_days,0),min(t.interval_days),max(t.interval_days), ...
        mean(t.mean_FD),std(t.mean_FD,0),sum(t.protocol=="COGTRN")]; %#ok<AGROW>
end
names = {'Participants','AgeMean','AgeSD','Female','Male','IntervalMean','IntervalSD', ...
    'IntervalMin','IntervalMax','MeanFD','SDofMeanFD','COGTRN'};
summary = [table(labels','VariableNames',{'Cohort'}),array2table(values,'VariableNames',names)];
writetable(summary,outPath,'FileType','text','Delimiter','\t');
end
