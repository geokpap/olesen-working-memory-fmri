function score_runs(manifestFile,outDir)
%SCORE_RUNS Score paired Olesen runs for accuracy, serial position, and latency.
% behavior_scoring.score_runs('private/runs.tsv','private/scored')
cols=["window","subject","group","visit","run","performance","events"];
M=readTsvText(manifestFile,cols); assert(~isempty(M),'Run manifest is empty.');
M.window=strip(M.window); M.subject=strip(M.subject); M.group=strip(M.group);
visit=str2double(M.visit); run=str2double(M.run);
assert(all(M.window~="" & M.subject~="" & ismember(M.group,["ALL","MB"]) & ismember(visit,[1 2]) & ismember(run,[1 2])), 'Invalid manifest fields.');
assert(height(unique(M(:,{'subject','group'})))==numel(unique(M.subject)),'Inconsistent diagnosis across visits.');
runKeys=table(M.window,M.subject,visit,run,'VariableNames',{'window','subject','visit','run'});
assert(height(unique(runKeys))==height(M),'Duplicate run.');
id=findgroups(M.window,M.subject);
assert(all(accumarray(id,1)==4),'Expected runs 1 and 2 at both assessments.');
opts=["performance_sha256","events_sha256","expected_control","expected_wm3","expected_wm5","allow_incomplete_tail"];
for key=opts
    if ~ismember(key,string(M.Properties.VariableNames)), M.(key)=strings(height(M),1); end
end
[base,~,~]=fileparts(manifestFile); allTrialRows=cell(height(M),1); allHits=cell(height(M),1);
for i=1:height(M)
    expectedText=[M.expected_control(i),M.expected_wm3(i),M.expected_wm5(i)];
    if all(expectedText==""), expected=[6 3 3];
    else, assert(all(expectedText~=""),'Set all three expected counts or none.'); expected=str2double(expectedText); end
    tail=M.allow_incomplete_tail(i); assert(ismember(tail,["","0","1"]),'Invalid allow_incomplete_tail.');
    f=sourcePath(base,M.performance(i));
    trials=performanceLog(logText(f,M.performance_sha256(i)),run(i),expected,tail=="1");
    haveEvents=M.events(i)~="";
    if haveEvents
        source=sourcePath(base,M.events(i));
        windows=trialEvents(trials,eventLog(logText(source,M.events_sha256(i))));
    end
    rows=cell(numel(trials),15); hits=cell(numel(trials),1);
    for j=1:numel(trials)
        t=trials(j); resp=t.response;
        if isempty(resp), collapsed=resp; else, collapsed=resp([true,diff(resp)~=0]); end
        h=false(1,numel(t.target)); k=min(numel(collapsed),numel(t.target)); h(1:k)=collapsed(1:k)==t.target(1:k);
        hits{j}=h;
        if haveEvents, [rt,lo,hi,status]=firstPress(windows(j),t);
        else, rt=NaN; lo=NaN; hi=NaN; status="events_not_supplied"; end
        rows(j,:)={M.window(i),M.subject(i),M.group(i),visit(i),t.condition,run(i),j,asArray(t.target), ...
            asArray(resp),asArray(collapsed),double(isequal(t.target,collapsed)),rt,lo,hi,status};
    end
    allTrialRows{i}=rows; allHits{i}=hits;
end
names={'window','subject','group','visit','condition','run','trial','target','response','collapsed_response','correct','latency_s','latency_min_s','latency_max_s','timing_status'};
T=cell2table(vertcat(allTrialRows{:}),'VariableNames',names); hits=vertcat(allHits{:});
for key=["window","subject","group","condition","target","response","collapsed_response","timing_status"], T.(key)=string(T.(key)); end
[G,K]=findgroups(T(:,{'window','subject','group','visit','condition'}));
counts=K; counts.correct=splitapply(@sum,T.correct,G); counts.n=accumarray(G,1);
L=K; L.n=counts.n; L.n_valid=splitapply(@(v)sum(isfinite(v)),T.latency_s,G); L.median_first_button_latency_s=splitapply(@(v)median(v,'omitnan'),T.latency_s,G);
posParts=cell(height(K),1);
for i=1:height(K)
    if K.condition(i)=="Control", continue; end
    h=vertcat(hits{G==i}); lengthTarget=size(h,2); part=K(repmat(i,lengthTarget,1),:);
    part.position=(1:lengthTarget)'; part.correct=sum(h,1)'; part.n=repmat(size(h,1),lengthTarget,1); part.accuracy_pct=100*part.correct./part.n; posParts{i}=part;
end
posParts=posParts(~cellfun(@isempty,posParts)); assert(~isempty(posParts),'No memory conditions.'); P=vertcat(posParts{:});
if ~isfolder(outDir), mkdir(outDir); end
writeTsv(T,fullfile(outDir,'trials.tsv')); writeTsv(counts,fullfile(outDir,'behavior_counts.tsv'));
writeTsv(L,fullfile(outDir,'participant_latency.tsv')); writeTsv(P,fullfile(outDir,'participant_positions.tsv'));
end

function text=asArray(v)
text="["+strjoin(string(v),", ")+"]";
if isempty(v), text="[]"; end
end

function path=sourcePath(root,name)
assert(strlength(name)>0,'Empty performance path.');
if startsWith(name,filesep) || startsWith(name,'\\') || ~isempty(regexp(char(name),'^[A-Za-z]:[/\\]','once'))
    path=name;
else
    path=fullfile(root,name);
end
end
