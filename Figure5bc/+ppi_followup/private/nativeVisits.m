function V=nativeVisits(root,groupRoot,P)
S=["bilateral_hippocampus","posterior_cingulate","left_middle_frontal"];
f=fullfile(root,'METHODS.json');methods=olesen.readJson(f);
assert(textHash(canonicalJson(fileread(f)))=="a6d9202e0ee04d7a6d54a870d4dac7b1acfd2deac49343be0ca8b6407902e4bd", ...
    'Unexpected original PPI method record.');
% The historical participant and visit keys used ASCII JSON strings.
q=@(v)string(jsonencode(char(v))); arr=@(elements)"["+strjoin(elements,", ")+"]";
runDirs=dir(fullfile(root,"run_models","*"));
folders=strings(0,1); who=strings(0,1); grp=strings(0,1); dates=strings(0,1); numbers=zeros(0,1);
for n=1:numel(runDirs)
    key=runDirs(n).name;
    if ~runDirs(n).isdir || isempty(regexp(key,'^[0-9a-f]{20}$','once')),continue;end
    folder=fullfile(string(runDirs(n).folder),string(key));
    spec=olesen.readJson(checkedFile(fullfile(folder,S(1)),"MODEL_SPEC.json"));
    token=regexp(char(spec.source_first_level), ...
        '/Olesen_(ALL|MB34)_taskdefined_STCcorrected_results/visit_fixed_effects/taskdefined_first_levels/([^/]+)_(\d{4}-\d{2}-\d{2})/run(01|02)/','tokens','once');
    if isempty(token),continue;end
    g="MB";if strcmp(token{1},'ALL'),g="ALL";end
    assert(startsWith(string(spec.signature),key) && nnz(P.group==g & P.participant==string(token{2}))==1, ...
        'Unexpected native run signature or owner.');
    folders(end+1,1)=folder; who(end+1,1)=string(token{2}); grp(end+1,1)=g; %#ok<AGROW>
    dates(end+1,1)=string(token{3});numbers(end+1,1)=str2double(token{4}); %#ok<AGROW>
end
rows=cell(height(P)*2*2*15,7);irow=0;roster=strings(0,1);evidence=strings(0,1);
for i=1:height(P)
    id=P.participant(i);g=P.group(i);
    uniqueDates=sort(unique(dates(who==id & grp==g)));
    assert(numel(uniqueDates)==2,'Expected two ordered original visits.');
    for day=1:2
        sel=find(who==id & grp==g & dates==uniqueDates(day));
        [ord,ix]=sort(numbers(sel));assert(isequal(ord,[1;2]),'Original fitted run pair not unique.');
        rf=folders(sel(ix));
        roster(end+1,1)=arr([q(g),q(id),string(day),q(uniqueDates(day))]); %#ok<AGROW>
        markers=strings(0,1);
        for seed=S
            rr=[string(olesen.sha256(fullfile(rf(1),seed,'DONE.json')));string(olesen.sha256(fullfile(rf(2),seed,'DONE.json')))];
            text='{"native_flameo_sha256": '+q(methods.tools.flameo.sha256)+', "run_receipts": '+ ...
                arr([q(rr(1)),q(rr(2))])+', "seed": '+q(seed)+', "source_sha256": '+q(methods.code_sha256.corrected_ppi_group_py)+'}';
            vid=textHash(text);
            parent=fullfile(root,"visit_models",seed,extractBefore(vid,25));
            for k=1:15
                fold=fullfile(parent,compose("cope%02d",k));done=fullfile(fold,"DONE.json");
                r=olesen.readJson(done);
                assert(string(r.seed)==seed && r.cope==k && string(r.fit_signature)==textHash(arr([q(vid),string(k)])), ...
                    'Original visit markers differ.');
                markers(end+1,1)=q(olesen.sha256(done)); %#ok<AGROW>
                if seed~=S(3)
                    irow=irow+1;rows(irow,:)={g,id,day,seed,k,fold,fullfile(rf,seed)};
                end
            end
        end
        evidence(end+1,1)=arr([arr([q(g),q(id)]),string(day),arr(markers)]); %#ok<AGROW>
    end
end
assert(textHash(arr(roster))=="5c63fb8917f6d76732849f31194d95c0086735b65d9c8db01c7f760c8075bc57", ...
    'Original paired roster fingerprint differs.');
toolnames=["flameo","fsl-cluster","fslmerge","smoothest"];tools=strings(1,4);
for j=1:4
    key=matlab.lang.makeValidName(char(toolnames(j)));
    tools(j)=q(toolnames(j))+": "+q(methods.tools.(key).sha256);
end
rawNames=string(methods.contrast_names);names=strings(size(rawNames));
for j=1:numel(names),names(j)=q(rawNames(j));end
identity='{"comparison": "MB34_vs_ALL", "contrasts": '+arr(names)+', "engine_sha256": '+ ...
    q(methods.code_sha256.historical_flame1_py)+', "evidence": '+arr(evidence)+ ...
    ', "role": "primary", "source_sha256": '+q(methods.code_sha256.corrected_ppi_group_py)+ ...
    ', "tools": {'+strjoin(tools,", ")+'}}';
[~,name]=fileparts(groupRoot);assert(startsWith(textHash(identity),name) && strlength(name)==24, ...
    'Original group identity does not bind these paired visits.');
V=table(string(rows(:,1)),string(rows(:,2)),cell2mat(rows(:,3)),string(rows(:,4)),cell2mat(rows(:,5)), ...
    string(rows(:,6)),'VariableNames',{'group','participant','visit','seed','cope','visit_dir'});
pairs=vertcat(rows{:,7});V.run1_dir=pairs(1:2:end);V.run2_dir=pairs(2:2:end);
end
