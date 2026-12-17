function C=coupling_gain(P,paired,archive,motionFile)
% Match each participant's WM5 change and covariates to its imaging row.
if strlength(string(paired))>0
    B=olesen.readTsv(paired);
    assert(height(B)==height(P) && numel(unique(string(B.participant)))==height(B), ...
        'Duplicate, extra or missing participant in behavior table.');
    [ok,idx]=ismember(P.participant,string(B.participant));
    assert(all(ok),'Incomplete behavior roster.');B=B(idx,:);
    assert(isequal(string(B.group),P.group),'Diagnosis differs between input tables.');
    B.group=string(B.group); B.sex=string(B.sex);
else
    B=fromArchive(P,archive,motionFile);
end
a=asNumber(B.baseline_age); sx=string(B.sex); group=string(B.group);
assert(all(isfinite(a) & a>0 & a<120) && all(ismember(sx,["M","F"])),'Invalid demographics.');
acc=zeros(height(P),2); fd=acc;
for day=1:2
    n=asNumber(B.(compose("wm5_trials_v%d",day)));right=asNumber(B.(compose("wm5_correct_v%d",day)));
    assert(all(isfinite([right;n])) && all(n>0 & right>=0 & right<=n & floor(right)==right & floor(n)==n), ...
        'WM5 exact counts or denominators invalid.');
    acc(:,day)=100*right./n; fd(:,day)=asNumber(B.(compose("mean_fd_v%d",day)));
end
assert(all(isfinite(fd) & fd>=0,'all'),'Invalid motion.');
C=table(group,acc(:,1),acc(:,2)-acc(:,1),a,sx,mean(fd,2),fd(:,2)-fd(:,1), ...
    'VariableNames',{'group','baseline_pp','gain_pp','age','sex','mean_fd','change_fd'});
end

function B=fromArchive(P,archive,motionFile)
folder=tempname;mkdir(folder);clean=onCleanup(@()rmdir(folder,'s')); %#ok<NASGU>
innerHash="8d478512b8b79ba729abb7e26885b04dd45272d15084488b115e2ee8edbd5f64";
z=java.util.zip.ZipFile(char(archive));closeZ=onCleanup(@()z.close());
if isempty(z.getEntry('PPI_INDIVIDUAL_DETAILS.json'))
    en=z.entries();hits={};
    while en.hasMoreElements()
        e=en.nextElement(); [~,name,ext]=fileparts(char(e.getName()));
        if strcmp([name ext],'Olesen_PPI_details_20261115_191718_f366c1.zip'),hits{end+1}=e;end %#ok<AGROW>
    end
    assert(numel(hits)==1,'Original nested details archive is missing or duplicated.');
    input=fullfile(folder,'details.zip');extractOne(z,hits{1},input);
else
    input=archive;
end
clear closeZ
assert(strcmpi(olesen.sha256(input),innerHash),'Unexpected original WM5 behavior archive.');
q=java.util.zip.ZipFile(char(input));closeQ=onCleanup(@()q.close()); %#ok<NASGU>
e=q.getEntry('PPI_INDIVIDUAL_DETAILS.json');assert(~isempty(e),'Missing archive member.');
details=fullfile(folder,'details.json');extractOne(q,e,details);
data=olesen.readJson(details);
assert(string(data.status)=="COMPLETE_EXTRACTION" && ~data.interrupted && isempty(data.failures) && ...
    data.expected_records==191 && data.extracted_records==191 && numel(data.rows)==191, ...
    'Original extraction is incomplete.');
behavior=data.people.MB34_taskdefined;
raw=fileread(motionFile); [text,members]=canonicalJson(raw);
if isstruct(jsondecode(raw)) && istable(members)
    hit=members.keys=="slice_timing_corrected"; assert(nnz(hit)==1,'Missing corrected FD series.');
    text=members.values(hit);
end
assert(textHash(text)=="36354d6d81512ba420c612b1cfb85f20e8df883d913326e287ea69a7a33fadfc", ...
    'Motion rows differ from archived STC estimate.');
motion=jsondecode(char(text)); assert(numel(behavior)==39 && numel(motion)==39,'Incomplete original pairs.');
B=P;B.baseline_age=zeros(height(P),1);B.sex=strings(height(P),1);
for d=1:2
    for key=["mean_fd_v","wm5_trials_v","wm5_correct_v"],B.(key+d)=zeros(height(B),1);end
end
roster=strings(0,1);
for i=1:height(P)
    bi=find(arrayfun(@(r)string(r.subject)==P.participant(i) && string(r.group)==P.group(i),behavior));
    mi=find(arrayfun(@(r)string(r.subject)==P.participant(i) && string(r.group)==P.group(i),motion));
    assert(isscalar(bi)&&isscalar(mi),'Duplicate or unmatched behavioral or motion participant.');
    b=behavior(bi); m=motion(mi);
    assert(any(strcmpi(string(b.eligible),["1","true"])) && b.demographics_verified && ...
        string(b.sex)==string(m.sex) && closeValue(asNumber(b.age),asNumber(m.age)) && ...
        datetime(b.date1,'InputFormat','yyyy-MM-dd')<datetime(b.date2,'InputFormat','yyyy-MM-dd'), ...
        'Ineligible or mismatched demographics/visits.');
    B.sex(i)=string(b.sex);B.baseline_age(i)=asNumber(b.age);
    for d=1:2
        dateKey="date"+d; n=asNumber(b.(compose("WM5_D%d_n",d)));right=asNumber(b.(compose("WM5_D%d_correct",d)));
        assert(string(b.(dateKey))==string(m.(dateKey)) && n>0 && right>=0 && right<=n && ...
            closeValue(asNumber(b.(compose("WM5_D%d_accuracy_pp",d))),100*right/n),'Visit or WM5 accuracy mismatch.');
        B.("wm5_trials_v"+d)(i)=n;B.("wm5_correct_v"+d)(i)=right;
        B.("mean_fd_v"+d)(i)=asNumber(m.("FD_Day"+d));
        roster(end+1,1)="["+string(jsonencode(char(P.group(i))))+", "+string(jsonencode(char(P.participant(i)))) ...
            +", "+d+", "+string(jsonencode(char(string(b.(dateKey)))))+"]"; %#ok<AGROW>
    end
    assert(closeValue(asNumber(b.WM5_gain_pp),asNumber(b.WM5_D2_accuracy_pp)-asNumber(b.WM5_D1_accuracy_pp)) && ...
        closeValue(asNumber(m.mean_FD),(B.mean_fd_v2(i)+B.mean_fd_v1(i))/2) && ...
        closeValue(asNumber(m.FD_change),B.mean_fd_v2(i)-B.mean_fd_v1(i)), 'Gain or FD disagrees with visit inputs.');
end
assert(textHash("["+strjoin(roster,", ")+"]")=="5c63fb8917f6d76732849f31194d95c0086735b65d9c8db01c7f760c8075bc57", ...
    'Original behavioral pair identities differ from archived group.');
end

function ok=closeValue(x,y)
ok=isfinite(x)&&isfinite(y)&&abs(x-y)<=1e-8+1e-5*abs(y);
end

function extractOne(z,entry,out)
% Copy only the named member into a generated temporary path.
source=z.getInputStream(entry);clean=onCleanup(@()source.close()); %#ok<NASGU>
file=java.io.File(char(out)); options=javaArray('java.nio.file.CopyOption',0);
java.nio.file.Files.copy(source,file.toPath(),options);
end
