function extract_task_example(performancePath,eventsPath,run,outDir)
%EXTRACT_TASK_EXAMPLE Recover the 12 trial rows and physical gamepad events.
trials=performanceLog(logText(performancePath),run,[6 3 3],false);
windows=trialEvents(trials,eventLog(logText(eventsPath)));
rows=cell(numel(trials),11); buttonParts=cell(numel(trials),1);
for i=1:numel(trials)
    t=trials(i); w=windows(i); assert(isfinite(w.blank),'Missing trial-ending blank.');
    [rt,~,~,status]=firstPress(w,t);
    keep=w.ticks>w.blank-120000; ticks=w.ticks(keep); bs=w.codes(keep);
    count=numel(bs); buttonRows=cell(count,8); cursor=1; chosen=zeros(1,nnz(bs==5)); ix=0;
    last=find(bs==5,1,'last'); if isempty(last), last=0; end
    directions=["up","left","down","right","select"]; steps=[-4,-1,4,1];
    for j=1:count
        button=bs(j);
        if button==5, ix=ix+1; chosen(ix)=cursor;
        else, cursor=mod(cursor-1+steps(button),16)+1; end
        sinceFirst=(ticks(j)-ticks(1))/10000;
        buttonRows(j,:)={i,t.condition,button,directions(button),sinceFirst,double(j<=last),cursor,rt+sinceFirst};
    end
    assert(isequal(chosen,t.response),'Physical selections disagree with saved response.');
    k=min(numel(chosen),numel(t.target)); hits=sum(chosen(1:k)==t.target(1:k)); moves=count-ix;
    if ix>0, ratio=moves/ix; else, ratio=NaN; end
    rows(i,:)={i,t.condition,w.mark/10000,numel(t.target),ix,hits,ix-hits,moves,ratio,rt,status}; buttonParts{i}=buttonRows;
end
T=cell2table(rows,'VariableNames',{'trial','condition','onset_s','target_count','selections','matched_positions','mismatched_positions','moves','moves_per_selection','first_press_latency_s','timing_status'});
B=cell2table(vertcat(buttonParts{:}),'VariableNames',{'trial','condition','button','action','time_since_first_press_s','through_final_select','cursor_position','time_since_recall_midpoint_s'});
if ~isfolder(outDir), mkdir(outDir); end
writeTsv(T,fullfile(outDir,'task_trials.tsv')); writeTsv(B,fullfile(outDir,'task_buttons.tsv'));
end
