function varargout=mb34_ffx_inputs(action,varargin)
switch action
    case 'read_matrix', [varargout{1:2}]=vest(varargin{1});
    case 'read_contrasts', [varargout{1:2}]=contrasts(varargin{1});
    case 'verify_fit_files', varargout{1}=assets(varargin{:});
    case 'prepare_context', varargout{1}=context(varargin{:});
    case 'load_reference'
        h=activation_preprocessing.nifti('info',fullfile(varargin{1},'data','standard','MNI152_T1_2mm.nii.gz'));
        assert(numel(h.shape)==3 && all(abs(h.pixdim(1:3)-2)<=1e-4),'Invalid MNI reference'); varargout{1}=h;
    case 'check_stamps', check(varargin{1});
    case 'grid', grid(varargin{:});
    case 'statistic_values', varargout{1}=stat(varargin{:});
    otherwise, error('Unknown first-level input operation');
end
end
function [header,x]=vest(path)
text=fileread(path); pos=strfind(text,'/Matrix'); assert(isscalar(pos),'Missing or ambiguous VEST /Matrix: %s',path);
header=text(1:pos-1); body=strtrim(text(pos+7:end)); assert(~isempty(body)); lines=regexp(body,'\r?\n','split'); data={};
for j=1:numel(lines)
    if isempty(strtrim(lines{j})), continue; end
    data{end+1}=str2double(regexp(strtrim(lines{j}),'\s+','split')); %#ok<AGROW>
end
x=vertcat(data{:}); assert(~isempty(x)&&all(isfinite(x(:))),'Malformed VEST data');
end
function [names,w]=contrasts(path)
[hdr,w]=vest(path); labels=regexp(hdr,'(?m)^/ContrastName(\d+)[ \t]+([^\r\n]+)','tokens');
assert(size(w,1)==15 && numel(labels)==15,'Missing contrast rows or names'); names=cell(1,15);
for j=1:15, assert(str2double(labels{j}{1})==j); names{j}=strtrim(labels{j}{2}); end
assert(numel(unique(names))==15 && all(~cellfun('isempty',names)),'Missing or duplicate contrast name');
end
function a=assets(folder,ref,varargin)
folder=activation_preprocessing.support('canon',folder); pin=containers.Map('KeyType','char','ValueType','any'); corrected=false;
if ~isempty(varargin), pin=varargin{1}; end
if numel(varargin)>=2, corrected=varargin{2}; end
names={'design.fsf','design.mat','design.con','stats/dof','mask.nii.gz'}; copes=cell(1,15); vars=copes;
for i=1:15, copes{i}=sprintf('stats/cope%d.nii.gz',i); vars{i}=sprintf('stats/varcope%d.nii.gz',i); end
names=[names copes vars]; files=cell(size(names)); stamps=cell(numel(names),2); hashes=cell(size(files));
for n=1:numel(names)
    rel=names{n}; raw=fullfile(folder,rel); candidates={raw};
    if endsWith(raw,'.nii.gz') && ~corrected && ~isKey(pin,rel), candidates{2}=raw(1:end-3); end
    found=candidates(cellfun(@isfile,candidates)); assert(~isempty(found),'Missing asset %s',raw);
    found=unique(cellfun(@(p)activation_preprocessing.support('canon',p),found,'UniformOutput',false));
    assert(numel(found)==1 && startsWith(found{1},[folder filesep]),'Asset ambiguous or leaves run: %s',raw);
    p=found{1}; files{n}=p; stamps(n,:)={p,activation_preprocessing.verified_io('stamp',p)};
    hashes{n}=activation_preprocessing.verified_io('stable_sha256',p);
    if corrected || isKey(pin,rel), assert(isKey(pin,rel) && strcmp(hashes{n},pin(rel)),'Pinned asset changed: %s',p); end
    if n>=5, grid(activation_preprocessing.nifti('info',p),ref); end
end
dof=str2double(strtrim(fileread(files{4}))); assert(isfinite(dof)&&dof>0); mask=stat(files{5},ref,false);
assert(all(mask(:)>=0)&&any(mask(:)>0),'Empty or negative brain mask'); check(stamps);
a=struct('design_fsf',files{1},'design_mat',files{2},'design_con',files{3},'dof',files{4},'mask',files{5},...
    'copes',{files(6:20)},'varcopes',{files(21:35)},'stamps',{stamps},'hashes',{hashes});
end
function ctx=context(runs,ref,expected)
assert(numel(runs)==2 && isequal([runs.run],[1 2]) && isequal(size(expected),[15 6]),'Need ordered run pair and 15 contrasts');
a={runs.assets}; support=true(ref.shape); inputs=cell(1,2); df=zeros(1,2); metadata=cell(1,2); stamps=vertcat(a{1}.stamps,a{2}.stamps); check(stamps);
for j=1:2
    vals=stat(a{j}.mask,ref,false); assert(all(vals(:)>=0)); support=support & vals>0;
    s=activation_preprocessing.firstlevel_fsf('inspect_fsf',a{j}.design_fsf);
    [nam,c]=contrasts(a{j}.design_con); [~,x]=vest(a{j}.design_mat);
    assert(isequal(nam,runs(j).contrast_names)&&size(c,2)==size(x,2)&&size(x,2)>=6 && all(abs(c(:,1:6)-expected)<=1e-8,'all') && all(abs(c(:,7:end))<=1e-8,'all'),'Fitted contrast definitions differ');
    titles={'controllearn','controlrecall','wm3learn','wm3recall','wm5learn','wm5recall'};
    for k=1:6
        assert(strcmp(regexprep(lower(s.settings(sprintf('fmri(evtitle%d)',k))),'[^a-z0-9]',''),titles{k}),'EV title/ordering differs');
    end
    assert(max(abs(c-c*pinv(x)*x),[],'all')<1e-7 && size(x,1)==s.npts-s.ndelete,'Nonestimable or inconsistent task GLM');
    inputs{j}=s.settings('feat_files(1)'); [~,base]=fileparts(inputs{j}); sn=regexp(base,'series_(\d+)','tokens','once');
    assert(~isempty(sn)&&str2double(sn{1})==runs(j).series,'BOLD series differs from roster');
    df(j)=str2double(strtrim(fileread(a{j}.dof))); assert(s.TR>0 && isfinite(df(j)) && df(j)>0);
    metadata{j}=struct('run',j,'series',runs(j).series,'TR',s.TR,'rows',size(x,1),'columns',size(x,2),'rank',rank(x),'residual_dof',df(j),'input',inputs{j});
end
assert(any(support(:)) && ~strcmp(inputs{1},inputs{2}),'Missing coverage or duplicate BOLD inputs'); initial=nnz(support);
% Stream images instead of retaining 60 whole-brain arrays; pin input identities between passes.
for k=1:15, for j=1:2
    stat(a{j}.copes{k},ref,false); v=stat(a{j}.varcopes{k},ref,true); support=support & v>0;
end; end
assert(any(support(:)),'Empty common positive-variance support'); check(stamps);
ctx=struct('reference',ref,'mask',support,'dofs',df,'assets',{a},'stamps',{stamps},'run_metadata',{metadata},...
    'coverage',struct('common_run_mask_voxels',initial,'common_positive_variance_voxels',nnz(support),'zero_variance_voxels_omitted',initial-nnz(support)));
end
function x=stat(p,ref,variance)
[h,v]=activation_preprocessing.nifti('read',p); grid(h,ref);
x=single(v); assert(all(isfinite(x(:))) && (~variance || all(x(:)>=0)),'Invalid statistic: %s',p);
end
function grid(h,ref)
assert(isequal(h.shape,ref.shape) && max(abs(h.affine(:)-ref.affine(:)))<=1e-4,'Image differs from reference grid');
end
function check(stamps)
for j=1:size(stamps,1), assert(isequal(stamps{j,2},activation_preprocessing.verified_io('stamp',stamps{j,1})),'Source changed after verification: %s',stamps{j,1}); end
end
