function result=run(manifest,window,out,analysis,checkOnly)
% Run native STC activation across the two selected assessments.
% result = activation_groups.run(manifest,'intervention',out,'all',false)
if nargin<4, analysis='all'; end
if nargin<5, checkOnly=false; end
manifest=canonicalPath(manifest); out=canonicalPath(out); analysis=char(analysis); window=char(window);
assert(ismember(analysis,{'flame','tfce','all'}),'Analysis must be flame, tfce or all');
switch window
    case 'intervention', comparison='MB34_vs_ALL'; role='primary'; nMb=22;
    case 'first_two', comparison='MB12_vs_ALL'; role='secondary'; nMb=21;
    otherwise, error('Unknown assessment window');
end
t=olesen.readTsv(manifest); n=height(t); needTFCE=~strcmp(analysis,'flame'); needFlame=~strcmp(analysis,'tfce');
fields={'group','participant','earlier_dir','later_dir'};
if needTFCE, fields=[fields,{'age','sex','earlier_motion1','earlier_motion2','later_motion1','later_motion2'}]; end
assert(all(ismember(fields,t.Properties.VariableNames)),'Protected manifest lacks required columns');
group=string(t.group); sid=string(t.participant); assert(isequal(group,[repmat("ALL",17,1);repmat("MB",nMb,1)]),'Invalid frozen diagnosis roster order/count');
assert(numel(unique(sid))==n && ~any(ismissing(sid)) && all(~cellfun('isempty',regexp(cellstr(sid),'^[A-Za-z0-9][A-Za-z0-9_.-]*$','once'))),'Invalid participant keys');
copes=1:15; if ~needFlame, copes=10:12; end
dirs=strings(n,2); motionFiles=strings(n,4); pins=string(manifest); root=fileparts(manifest); phases=["earlier","later"]; fd=zeros(n,2);
for i=1:n
    for d=1:2
        label=phases(d); dirs(i,d)=resolveInput(root,t.(label+"_dir")(i)); vf=dirs(i,d);
        assert(isfolder(vf),'Missing visit folder');
        assert(~strcmp(char(vf),out) && ~startsWith(out,char(vf+filesep)),'Output is inside a source visit');
        pins(end+1)=fullfile(vf,'mask.nii.gz'); %#ok<AGROW>
        for k=copes
            prefix=fullfile(vf,sprintf('cope%d.feat',k),'stats');
            pins(end+1:end+2)=[string(fullfile(prefix,'cope1.nii.gz')),string(fullfile(prefix,'varcope1.nii.gz'))]; %#ok<AGROW>
        end
        if needTFCE
            allFD=cell(1,2);
            for j=1:2
                name=label+"_motion"+string(j); path=resolveInput(root,t.(name)(i));
                motionFiles(i,2*(d-1)+j)=path; pins(end+1)=string(path); %#ok<AGROW>
                allFD{j}=activation_groups.tfce_core('fd',readmatrix(path,'FileType','text'));
            end
            fd(i,d)=mean(vertcat(allFD{:}));
        end
    end
end
assert(numel(unique(dirs(:)))==2*n,'Duplicate protected visit');
x=[];
if needTFCE
    assert(numel(unique(motionFiles(:)))==4*n,'Duplicate motion files');
    assert(all(t.age>0 & t.age<120),'Invalid baseline age');
    covariates=table(group,double(t.age),string(t.sex),mean(fd,2),fd(:,2)-fd(:,1),...
        'VariableNames',{'group','age','sex','mean_FD','FD_change'});
    x=activation_groups.tfce_core('design',covariates);
end
pins=unique(pins(:),'stable'); assert(all(isfile(pins)),'Missing protected file');
assert(~any(pins==string(out) | startsWith(pins,string(out)+filesep)),'Output contains input files');
spec={window,analysis,cellstr(group),cellstr(sid),x}; inputKey=fileKey(pins,spec);
result=struct('window',window,'participants',n,'input_count',numel(pins),'input_sha256',inputKey);
if checkOnly, return; end
setenv('FSLOUTPUTTYPE','NIFTI_GZ');
for v={'OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS'}, setenv(v{1},'1'); end
commands={'fslmerge'};
if needFlame, commands=[commands,{'flameo','smoothest','fsl-cluster'}]; end
if needTFCE, commands{end+1}='randomise'; end
binaries=cellfun(@toolPath,commands,'UniformOutput',false);
here=fileparts(mfilename('fullpath')); own=dir(fullfile(here,'**','*.m'));
sources=arrayfun(@(r)fullfile(r.folder,r.name),own,'UniformOutput',false);
bind=fileKey([binaries(:);sources(:)],{inputKey,version});
if ~isfolder(out), mkdir(out); end
handle=java.io.RandomAccessFile(fullfile(out,'.activation.lock'),'rw'); fileGuard=onCleanup(@()handle.close()); %#ok<NASGU>
lock=handle.getChannel().tryLock(); assert(~isempty(lock),'Another writer owns this output');
locked=onCleanup(@()lock.release()); %#ok<NASGU>
receipt=fullfile(out,'RUN_BINDING.json');
if isfile(receipt)
    oldBinding=olesen.readJson(receipt); assert(strcmp(oldBinding.signature,bind),'Different inputs or software; use a new output directory');
else
    existing=dir(out); assert(isempty(setdiff({existing.name},{'.','..','.activation.lock'})),'Use a fresh protected output');
    olesen.writeJson(struct('signature',bind,'input_count',numel(pins),'window',window,'analysis',analysis),receipt);
end
[names,~]=contrasts(); combined='combined_visit2_minus_visit1'; allMaps=cell(numel(copes),1); allClusters=allMaps;
common=true(91,109,91); tfPaths=cell(3,1); reference=[];
for ci=1:numel(copes)
    k=copes(ci); cp=strings(n,1); vp=cp; mp=cp; fprintf('Processing COPE %d (%s)\n',k,names(k));
    for i=1:n
        args=cell(1,6);
        for d=1:2
            f=dirs(i,d); sd=fullfile(f,sprintf('cope%d.feat',k),'stats'); j=(d-1)*3;
            args(j+(1:3))=cellstr([string(fullfile(sd,'cope1.nii.gz')),string(fullfile(sd,'varcope1.nii.gz')),string(fullfile(f,'mask.nii.gz'))]);
        end
        dest=fullfile(out,'subjects',group(i),sid(i),sprintf('cope%d',k),'combined',combined);
        sub=activation_groups.historical_flame1('difference',dest,args{:});
        cp(i)=sub.cope; vp(i)=sub.varcope; mp(i)=sub.mask;
    end
    if needFlame
        for model={'ALL','MB','ALL_vs_MB'}
            m=model{1}; dirFit=fullfile(out,'models',combined,sprintf('cope%d',k),m);
            fitted=activation_groups.historical_flame1('fit',dirFit,m,group,cp,vp,mp);
            dest=fullfile(out,'clusters',sprintf('cope%d',k),m);
            [rows,sm]=activation_groups.historical_flame1('cluster',dest,fitted);
            if strcmp(m,'ALL_vs_MB')
                [allMaps{ci},allClusters{ci}]=activation_groups.cluster_summary(rows,sm,comparison,role,k,names(k),17,nMb);
            end
        end
    end
    if needTFCE && ismember(k,10:12)
        tfPaths{k-9}=cellstr(cp);
        for i=1:n, [a,reference]=mniRead(mp(i)); common=common & a>0; end
    end
end
if needFlame
    olesen.writeTsv(vertcat(allMaps{:}),fullfile(out,'CONTRAST_SUMMARY.tsv'));
    olesen.writeTsv(vertcat(allClusters{:}),fullfile(out,'CLUSTERS.tsv'));
end
if needTFCE
    assert(any(common(:)),'Empty adjusted whole-brain support');
    tables=cell(3,1);
    for k=10:12
        dest=fullfile(out,'adjusted',sprintf('cope%02d',k));
        s=activation_groups.tfce_core('fit',dest,k,x,tfPaths{k-9},common,reference);
        s.contrast_name=repmat(names(k),height(s),1); tables{k-9}=s;
    end
    olesen.writeTsv(vertcat(tables{:}),fullfile(out,'ADJUSTED_TFCE_RESULTS.tsv'));
end
assert(strcmp(fileKey(pins,spec),inputKey),'Protected inputs changed during the fit');
result.signature=bind; result.analysis=analysis;
olesen.writeJson(result,fullfile(out,'COMPLETE.json'));
end

function p=resolveInput(root,p)
p=char(string(p)); assert(~isempty(p) && ~strcmp(p,'<missing>'),'Missing input path');
f=java.io.File(p); if ~f.isAbsolute(), p=fullfile(root,p); end
p=canonicalPath(p);
end
