function validate_translation()
%VALIDATE_TRANSLATION Build fabricated logs and exercise all three public scorers.
work=tempname; mkdir(work); cleanup=onCleanup(@()rmdir(work,'s')); %#ok<NASGU>
for r=1:2, fakeRun(work,r); end
% Duplicate the synthetic log under independent pseudonyms and visits. The
% identifiers deliberately include leading zeros to check text preservation.
people=["001","002","003","004"]; groups=["ALL","ALL","MB","MB"];
records=cell(16,7); i=0;
for s=1:4
    for v=1:2
        for r=1:2
            i=i+1; records(i,:)={"DEMO",people(s),groups(s),v,r,"perf"+string(r)+".txt","event"+string(r)+".log"};
        end
    end
end
manifest=cell2table(records,'VariableNames',{'window','subject','group','visit','run','performance','events'});
writeTsv(manifest,fullfile(work,'runs.tsv')); out=fullfile(work,'scores');
behavior_scoring.score_runs(fullfile(work,'runs.tsv'),out);
c=readTsvText(fullfile(out,'behavior_counts.tsv'),["subject","group","condition","n","correct"]);
assert(height(c)==24 && isequal(sort(unique(c.subject)),people.'));
assert(all(str2double(c.n(c.condition=="Control"))==12) && all(str2double(c.n(c.condition~="Control"))==6));
assert(all(c.correct==c.n)); % One repeated adjacent selection per run is collapsed.
l=readTsvText(fullfile(out,'participant_latency.tsv'),["n_valid","median_first_button_latency_s"]);
assert(all(abs(str2double(l.median_first_button_latency_s)-.1)<1e-11));
p=readTsvText(fullfile(out,'participant_positions.tsv'),["position","accuracy_pct"]);
assert(height(p)==64 && all(str2double(p.accuracy_pct)==100));
draws=repmat(uint8([1 1;1 2;2 1;2 2]),12500,1);
b_ALL=draws; b_MB=draws; c_ALL=draws; c_MB=draws; %#ok<NASGU>
plan=fullfile(work,'custom.mat'); save(plan,'b_ALL','b_MB','c_ALL','c_MB');
S=behavior_scoring.summarize_fig2(out,fullfile(work,'summaries'),"DEMO",plan);
assert(all(S.a.mean_pct==100 & S.a.ci_low_pct==100 & S.a.ci_high_pct==100));
assert(all(S.b.difference_pp==0 & S.b.ci_low_pp==0 & S.b.ci_high_pp==0));
assert(all(abs(S.c.mean_latency_s-.1)<1e-11) && all(S.d.mean_pct==100));
example=fullfile(work,'example'); behavior_scoring.extract_task_example(fullfile(work,'perf1.txt'),fullfile(work,'event1.log'),1,example);
t=readTsvText(fullfile(example,'task_trials.tsv'),["trial","selections","moves_per_selection"]);
assert(height(t)==12 && str2double(t.selections(1))==6 && abs(str2double(t.moves_per_selection(1))-4/6)<1e-12);
fprintf('Behavior scoring passed the synthetic two-group, paired-assessment run, positioning, timing, and bootstrap checks.\n');
end

function fakeRun(work,run)
conditions=[repmat("Control",1,6),repmat("WM3",1,3),repmat("WM5",1,3)];
p=fopen(fullfile(work,"perf"+string(run)+".txt"),'w'); assert(p>=0); pcl=onCleanup(@()fclose(p)); %#ok<NASGU>
e=fopen(fullfile(work,"event"+string(run)+".log"),'w'); assert(e>=0); ecl=onCleanup(@()fclose(e)); %#ok<NASGU>
fprintf(p,'Olesen Working Memory Task %d\n',run);
for i=1:12
    cond=conditions(i); if cond=="WM3", n=3; else, n=5; end
    target=1:n; selections=target;
    if i==1, selections=[1,target]; end
    code='WM'; if cond=="Control", code='Control'; end
    fprintf(p,'%s: %s\nResponse: %s\n',code,sprintf('%d ',target),sprintf('%d ',selections));
    mark=i*350000; onset=mark+n*14000; tick=onset+1000; pos=1;
    fprintf(e,'demo\t1\tManual\t%s-task\t%d\n',cond,mark);
    for selected=selections
        while pos<selected
            fprintf(e,'demo\t1\tResponse\t4\t%d\n',tick); pos=pos+1; tick=tick+500;
        end
        fprintf(e,'demo\t1\tResponse\t5\t%d\n',tick); last=tick; tick=tick+500;
    end
    fprintf(p,'Time: %d\n',(last-onset)/10);
    fprintf(e,'demo\t1\tPicture\tblank\t%d\n',onset+120000);
end
end
