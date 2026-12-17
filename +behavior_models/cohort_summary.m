function result=cohort_summary(roster,pairs,out)
% Aggregate reviewed cohort membership, assignment, interval and overlap.
r=behavior_models.model_inputs.records(roster,{'subject','group','protocol'});
columns=r.Properties.VariableNames;
if ismember('window',columns), r=r(r.window=="MB34",:); end
if all(ismember({'assignment','include'},columns))
    assignment=strtrim(r.assignment);
    assert(all(ismember(r.include,["0","1"])) && ...
        isequal(r.include=="1",assignment=="training"),'Inclusion disagrees with adjudicated assignment');
else
    assert(all(ismember({'window','training_assignment'},columns)) && ...
        ~any(ismember({'assignment','include'},columns)),'Supply the full adjudicated or historical roster schema');
    assignment=strtrim(r.training_assignment);
    assignment(assignment=="")="unknown";
end
assert(all(ismember(assignment,["training","waitlist","not_enrolled","unknown"])), ...
    'Unrecognized assignment code');
assert(height(r)>0 && numel(unique(r.subject))==height(r) && all(r.subject~="" & ...
    ismember(r.group,["ALL","MB"]) & ismember(r.protocol,["SJMB12","COGTRN"])),'Invalid primary roster');
result.primary_n=height(r);
counts=containers.Map('KeyType','char','ValueType','double');
for j=1:height(r)
    k=char(r.group(j)+"/"+r.protocol(j)); if ~isKey(counts,k), counts(k)=0; end
    counts(k)=counts(k)+1;
end
result.primary_by_diagnosis_and_protocol=counts;
mb=r(r.group=="MB",:); a=assignment(r.group=="MB");
statuses=struct();
for protocol=reshape(unique(mb.protocol),1,[])
    chosen=mb.protocol==protocol; total=struct();
    for status=reshape(unique(a(chosen)),1,[]), total.(char(status))=sum(chosen & a==status); end
    statuses.(char(protocol))=total;
end
result.primary_MB_training_status_by_protocol=statuses;
result.primary_ALL_documented_training=sum(r.group=="ALL" & assignment=="training");
result.primary_MB_documented_training=sum(a=="training"); result.primary_MB_assignment_unresolved=sum(a=="unknown");
p=behavior_models.model_inputs.records(pairs,{'interval','subject','earlier_session','later_session','interval_days'});
wins=["TP1-TP2","TP2-TP3","TP3-TP4","TP4-TP5"]; days=str2double(p.interval_days);
assert(all(ismember(p.interval,wins) & p.subject~="" & p.earlier_session~="" & p.later_session~="" & ...
    p.earlier_session~=p.later_session & isfinite(days) & days==fix(days) & days>0) && ...
    height(unique(p(:,{'subject','interval'})))==height(p),'Invalid visit pair');
result.MB_distinct_participants_across_pairs=numel(unique(p.subject));
s1=p(:,{'subject','earlier_session'}); s2=p(:,{'subject','later_session'});
s1.Properties.VariableNames{2}='session'; s2.Properties.VariableNames{2}='session';
result.MB_distinct_assessments_across_pairs=height(unique([s1;s2]));
n=containers.Map('KeyType','char','ValueType','double');
for w=wins, k=sum(p.interval==w); assert(k>0,'Empty interval'); n(char(w))=k; end
result.MB_pairs_by_interval=n;
a=p(p.interval==wins(1),{'subject','earlier_session','later_session'}); b=p(p.interval==wins(3),a.Properties.VariableNames);
result.MB_people_shared_by_first_and_third_window=numel(intersect(a.subject,b.subject));
result.MB_identical_physical_pairs_in_first_and_third_windows=height(intersect(a,b));
d=days(p.interval==wins(4));
result.TP4_TP5_interval_days=struct('n',numel(d),'median',median(d),'min',min(d),'max',max(d));
behavior_models.model_inputs.write_json(fullfile(out,'cohort_summary.json'),result);
end
