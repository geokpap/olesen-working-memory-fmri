function varargout = historical_flame1(action, varargin)
% Shared MATLAB implementation of the recovered FLAME1 engine for activation and PPI.
switch lower(char(action))
    case 'vest'
        writeVest(varargin{:});
    case 'difference'
        [varargout{1:nargout}]=difference(varargin{:});
    case 'fit'
        [varargout{1:nargout}]=fit(varargin{:});
    case 'cluster'
        [varargout{1:nargout}]=cluster(varargin{:});
    otherwise
        error('Unknown historical_flame1 operation: %s',action);
end
end

function writeVest(path,x,kind)
assert(ismatrix(x) && ~isempty(x) && all(isfinite(x(:))),'Invalid VEST matrix');
[n,p]=size(x); kind=char(kind); assert(ismember(kind,{'mat','con','grp'}),'Invalid VEST type');
f=fopen(path,'w'); assert(f>=0,'Cannot write %s',path); c=onCleanup(@()fclose(f)); %#ok<NASGU>
fprintf(f,'/NumWaves %d\n',p);
if strcmp(kind,'con'), fprintf(f,'/NumContrasts %d\n',n); nheights=n;
else, fprintf(f,'/NumPoints %d\n',n); nheights=p; end
if ~strcmp(kind,'grp'), fprintf(f,'/PPheights'); fprintf(f,' %.0f',ones(1,nheights)); fprintf(f,'\n'); end
fprintf(f,'/Matrix\n');
for i=1:n
    fprintf(f,'%.17g',x(i,1)); fprintf(f,' %.17g',x(i,2:end)); fprintf(f,'\n');
end
end

function out = difference(folder, c1, v1, m1, c2, v2, m2)
folder=canonicalPath(folder);
paths={c1,v1,m1,c2,v2,m2}; key=fileKey(paths,{'change-v1',olesen.sha256(mfilename('fullpath')+".m")});
[tmp,guard,done]=startStage(folder,key); %#ok<ASGLU>
if ~done
    [a,ref]=mniRead(c1); b=mniRead(c2); x=mniRead(v1); y=mniRead(v2); pre=mniRead(m1); post=mniRead(m2);
    assert(all(x(:)>=0 & y(:)>=0 & pre(:)>=0 & post(:)>=0),'Negative variance or mask');
    support=pre>0 & post>0 & x>0 & y>0;
    assert(any(support(:)),'Empty paired support');
    delta=b-a; variance=x+y;
    assert(all(isfinite(delta(:))) && all(isfinite(variance(:))),'Overflow in delta or variance');
    mniWrite(fullfile(tmp,'cope.nii.gz'),delta,ref);
    mniWrite(fullfile(tmp,'varcope.nii.gz'),variance,ref);
    mniWrite(fullfile(tmp,'mask.nii.gz'),uint8(support),ref);
    finishStage(tmp,folder,key,{'cope.nii.gz','varcope.nii.gz','mask.nii.gz'});
end
out=struct('folder',folder,'cope',fullfile(folder,'cope.nii.gz'),'varcope',fullfile(folder,'varcope.nii.gz'),...
           'mask',fullfile(folder,'mask.nii.gz'));
end

function out = fit(folder, model, groups, cp, vp, mp)
folder=canonicalPath(folder); model=char(model); groups=string(groups(:)); cp=string(cp(:)); vp=string(vp(:)); mp=string(mp(:));
assert(ismember(model,{'ALL','MB','ALL_vs_MB'}) && all(ismember(groups,["ALL","MB"])),'Invalid diagnosis model');
assert(numel(groups)==numel(cp) && numel(cp)==numel(vp) && numel(vp)==numel(mp),'Mismatched input lists');
between=strcmp(model,'ALL_vs_MB');
keep=between | groups==string(model); groups=groups(keep); cp=cp(keep); vp=vp(keep); mp=mp(keep); n=numel(groups);
cp=string(cellfun(@canonicalPath,cellstr(cp),'UniformOutput',false));
vp=string(cellfun(@canonicalPath,cellstr(vp),'UniformOutput',false));
mp=string(cellfun(@canonicalPath,cellstr(mp),'UniformOutput',false));
if between
    x=[groups=="ALL",groups=="MB"]; contrasts=[1 -1;-1 1]; varianceGroups=1+double(groups=="MB");
    dirs={'ALL_gt_MB','MB_gt_ALL'};
else
    x=ones(n,1); contrasts=1; varianceGroups=ones(n,1); dirs={[model '_positive']};
end
assert(n>size(x,2) && rank(double(x))==size(x,2),'Insufficient design rank');
merge=toolPath('fslmerge'); flame=toolPath('flameo'); df=n-size(x,2);
key=fileKey([cp;vp;mp;string(merge);string(flame);string(mfilename('fullpath')+".m")],{'flame1-v1',model,cellstr(groups)});
[tmp,guard,done]=startStage(folder,key); %#ok<ASGLU>
if ~done
    support=true(91,109,91);
    for j=1:n
        [m,ref]=mniRead(mp(j)); support=support & m>0;
    end
    assert(any(support(:)),'Empty group coverage');
    mniWrite(fullfile(tmp,'mask.nii.gz'),uint8(support),ref);
    writeVest(fullfile(tmp,'design.mat'),double(x),'mat'); writeVest(fullfile(tmp,'design.con'),contrasts,'con');
    writeVest(fullfile(tmp,'design.grp'),varianceGroups,'grp');
    runLogged([{merge,'-t','cope_4d.nii.gz'},cellstr(cp)'],tmp,'cope_merge.log');
    runLogged([{merge,'-t','varcope_4d.nii.gz'},cellstr(vp)'],tmp,'varcope_merge.log');
    runLogged({flame,'--copefile=cope_4d.nii.gz','--varcopefile=varcope_4d.nii.gz',...
      '--maskfile=mask.nii.gz','--designfile=design.mat','--tcontrastsfile=design.con',...
      '--covsplitfile=design.grp','--runmode=flame1','--ld=stats'},tmp,'flameo.log');
    native=fullfile(tmp,'stats','mask.nii.gz');
    if isfile(native), assert(isequal(mniRead(native)>0,support),'FLAME changed the supplied mask'); end
    names={'mask.nii.gz','design.mat','design.con','design.grp','flameo.log','stats/res4d.nii.gz','fit.json'};
    for j=1:numel(dirs)
        fields={'cope','varcope','tstat','zstat'}; values=cell(1,4);
        for k=1:4
            f=sprintf('stats/%s%d.nii.gz',fields{k},j);
            a=mniRead(fullfile(tmp,f)); values{k}=a(support); names{end+1}=f; %#ok<AGROW>
        end
        eff=values{1}; var=values{2}; t=values{3}; z=values{4};
        assert(all(var>0) && all(abs(t-eff./sqrt(var))<=1e-4+1e-3*abs(eff./sqrt(var))) && ...
               all(sign(z)==sign(eff) | abs(z)<1e-5),'Inconsistent native FLAME statistics');
    end
    [~,res]=mniRead(fullfile(tmp,'stats','res4d.nii.gz'),true);
    assert(isequal(res.shape,[91,109,91,n]),'Unexpected FLAME residual shape');
    olesen.writeJson(struct('mask_voxels',nnz(support)),fullfile(tmp,'fit.json'));
    delete(fullfile(tmp,'cope_4d.nii.gz'),fullfile(tmp,'varcope_4d.nii.gz'));
    finishStage(tmp,folder,key,names);
end
meta=olesen.readJson(fullfile(folder,'fit.json'));
out=struct('folder',folder,'stats',fullfile(folder,'stats'),'mask',fullfile(folder,'mask.nii.gz'),...
    'residual_df',df,'mask_voxels',meta.mask_voxels,'model',model,'n',n,'directions',{dirs});
end

function [rows,summary]=cluster(folder,fit)
folder=canonicalPath(folder); smooth=toolPath('smoothest'); clusterTool=toolPath('fsl-cluster');
dirs=cellstr(string(fit.directions)); idx=1:numel(dirs); signs=ones(size(idx));
if ~strcmp(fit.model,'ALL_vs_MB')
    dirs{end+1}=[fit.model '_negative']; idx(end+1)=1; signs(end+1)=-1;
end
zfiles=arrayfun(@(j)fullfile(fit.stats,sprintf('zstat%d.nii.gz',j)),unique(idx),'UniformOutput',false);
res=fullfile(fit.stats,'res4d.nii.gz');
key=fileKey([{fit.mask,res,smooth,clusterTool},zfiles],{'clusters-v1',fit.model,fit.residual_df,olesen.sha256(mfilename('fullpath')+".m")});
[tmp,guard,done]=startStage(folder,key); %#ok<ASGLU>
if done
    rows=olesen.readTsv(fullfile(folder,'clusters.tsv')); if isempty(rows), rows=emptyClusters(); end
    summary=olesen.readTsv(fullfile(folder,'summary.tsv')); return
end
txt=runLogged({smooth,'-d',num2str(fit.residual_df),'-m',fit.mask,'-r',res},tmp,'smoothness.txt');
dlh=parseSmooth(txt,'DLH'); vol=parseSmooth(txt,'VOLUME');
assert(dlh>0 && vol>0 && vol==floor(vol) && vol<=fit.mask_voxels,'Invalid residual smoothness');
coverage=mniRead(fit.mask)>0; rows=emptyClusters(); summaries=cell(0,6);
files={'smoothness.txt','summary.tsv','clusters.tsv'};
for d=1:numel(dirs)
    [z,ref]=mniRead(fullfile(fit.stats,sprintf('zstat%d.nii.gz',idx(d)))); z=z*signs(d);
    for threshold=[2.3 3.1]
        tag=[dirs{d} '_Z' strrep(num2str(threshold,'%.1f'),'.','p')];
        index=[tag '_index.nii.gz']; thresholded=[tag '_thresholded_z.nii.gz']; textFile=[tag '.txt'];
        selected=coverage & double(z)>threshold;
        if any(selected(:))
            signed=zeros(size(z),'single'); signed(selected)=z(selected);
            mniWrite(fullfile(tmp,'signed_input.nii.gz'),signed,ref);
            txt=runLogged({clusterTool,'--in=signed_input.nii.gz',['--thresh=' num2str(threshold)],...
                '--pthresh=0.05',['--dlh=' num2str(dlh,'%.17g')],['--volume=' num2str(vol)],...
                '--connectivity=26','--mm',['--oindex=' index],['--othresh=' thresholded]},tmp,textFile);
            delete(fullfile(tmp,'signed_input.nii.gz'));
        else
            mniWrite(fullfile(tmp,index),zeros(size(z),'int32'),ref);
            mniWrite(fullfile(tmp,thresholded),zeros(size(z),'single'),ref);
            txt='No voxels exceeded the cluster-forming threshold.'; writeText(fullfile(tmp,textFile),txt);
        end
        a=mniRead(fullfile(tmp,index)); th=mniRead(fullfile(tmp,thresholded));
        assert(all(a(:)>=0 & a(:)==fix(a(:))) && ~any(a(:)>0 & ~selected(:)),'Invalid cluster index');
        observed=unique(a(a>0)); records=parseFsl(txt,dirs{d},threshold);
        assert(isequal(sort(double(observed(:))),sort(records.cluster_id(:))),'Index and table IDs differ');
        for j=1:height(records)
            assert(nnz(a==records.cluster_id(j))==records.voxels(j),'Index size differs from report');
        end
        assert(all(abs(th(:)-z(:).*(a(:)>0))<1e-4+1e-5*abs(th(:))),'Inconsistent thresholded Z');
        rows=[rows;records]; %#ok<AGROW>
        p=NaN; if ~isempty(records), p=min(records.cluster_FWE_p_within_map); end
        summaries(end+1,:)={string(dirs{d}),threshold,fit.n,height(records),p,fit.mask_voxels}; %#ok<AGROW>
        files=[files,{index,thresholded,textFile}]; %#ok<AGROW>
    end
end
summary=cell2table(summaries,'VariableNames',{'direction','cluster_forming_Z','participants','surviving_clusters','smallest_reported_surviving_cluster_p','mask_voxels'});
olesen.writeTsv(rows,fullfile(tmp,'clusters.tsv')); olesen.writeTsv(summary,fullfile(tmp,'summary.tsv'));
finishStage(tmp,folder,key,files);
end

function t=emptyClusters()
names={'direction','cluster_forming_Z','cluster_id','voxels','cluster_FWE_p_within_map','peak_Z','peak_x_mm','peak_y_mm','peak_z_mm','center_x_mm','center_y_mm','center_z_mm'};
t=table('Size',[0,numel(names)],'VariableTypes',[{'string'},repmat({'double'},1,11)],'VariableNames',names);
end
function t=parseFsl(txt,dir,z)
t=emptyClusters(); lines=regexp(char(txt),'\r?\n','split');
for i=1:numel(lines)
    if isempty(regexp(lines{i},'^\s*\d+\s','once')), continue; end
    vals=sscanf(lines{i},'%f')'; assert(numel(vals)==11,'Unexpected FSL cluster table');
    assert(vals(3)>=0 && vals(3)<=.05,'Invalid cluster p');
    t(end+1,:)=[{string(dir),z},num2cell(vals([1 2 3 5:11]))]; %#ok<AGROW>
end
end
function n=parseSmooth(txt,label)
m=regexp(char(txt),['(?m)^\s*' label '\s+(\S+)'],'tokens','once');
assert(~isempty(m),'Missing smoothest output %s',label); n=str2double(m{1}); assert(isfinite(n));
end
