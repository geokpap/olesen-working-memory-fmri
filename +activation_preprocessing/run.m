function completed=run(roster,cohort,dataRoot,out,varargin)
% Fit two STC-corrected, derivative-free runs and individual assessment fixed effects.
% completed = activation_preprocessing.run(roster,cohort,dataRoot,out,'Participant',code,'Visit',code)
opts=inputParser; addParameter(opts,'Participant',''); addParameter(opts,'Visit',''); parse(opts,varargin{:});
cohort=char(cohort); cohorts={'ALL','MB34','MB12'}; assert(ismember(cohort,cohorts),'Unknown cohort');
canon=@(p)activation_preprocessing.support('canon',p); dataRoot=canon(dataRoot); out=canon(out);
assert(isfolder(dataRoot) && ~strcmp(out,dataRoot) && ~startsWith(out,[dataRoot filesep]) && ~startsWith(dataRoot,[out filesep]),'Select separate private input and output roots');
path=@(p)privatepath(dataRoot,char(p)); fsldir=getenv('FSLDIR'); assert(isfolder(fsldir),'Set FSLDIR and source FSL before starting MATLAB');
setenv('FSLOUTPUTTYPE','NIFTI_GZ');
for key={'OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS'}, setenv(key{1},'1'); end
for exe={'feat_model','feat','flameo'}, activation_preprocessing.support('binary',exe{1}); end
items=olesen.readJson(roster); visits=activation_preprocessing.support('seq',items.visits); seen={}; selected={};
for j=1:numel(visits)
    v=visits{j}; assert(ismember(v.cohort,cohorts),'Unknown cohort in roster');
    slug(v.participant); slug(v.visit); key=strjoin({v.cohort,v.participant,v.visit},'/'); assert(~ismember(key,seen),'Repeated cohort/participant/visit'); seen{end+1}=key; %#ok<AGROW>
    if ~strcmp(v.cohort,cohort), continue; end
    rows=activation_preprocessing.support('seq',v.runs); assert(numel(rows)==2 && rows{1}.run==1 && rows{2}.run==2 && rows{1}.series~=rows{2}.series,'Expected two distinct ordered acquisitions');
    for i=1:2
        r=rows{i}; assert(xor(has(r,'native'),has(r,'preprocessed')) && (has(r,'events')||has(r,'task_log')),'Invalid native/corrected or event bindings');
        if has(r,'events'), ev=activation_preprocessing.support('seq',r.events); assert(numel(ev)==6 && numel(unique(ev))==6,'Provide six ordered events'); end
    end
    if (~isempty(opts.Results.Participant)&&~strcmp(opts.Results.Participant,v.participant)) || (~isempty(opts.Results.Visit)&&~strcmp(opts.Results.Visit,v.visit)), continue; end
    selected{end+1}=v; %#ok<AGROW>
end
assert(~isempty(selected),'No visits match roster and filters');
reference=activation_preprocessing.mb34_ffx_inputs('load_reference',fsldir); expected=olesen.readJson(fullfile(fileparts(mfilename('fullpath')),'contrasts.json')); completed={};
for j=1:numel(selected)
    v=selected{j}; dest=fullfile(out,cohort,v.participant,v.visit); activation_preprocessing.support('mkdir',dest);
    rows=activation_preprocessing.support('seq',v.runs); anatomy=fullfile(dest,'anatomy');
    if any(cellfun(@(r)has(r,'native'),rows)), activation_preprocessing.preprocess('prepare_anatomy',path(v.t1),anatomy,fsldir); end
    runs=cell(1,2);
    for i=1:2
        row=rows{i}; prefix=sprintf('run%02d',i);
        if has(row,'native')
            [bold,motion]=activation_preprocessing.preprocess('prepare_run',row.native,row.series,fullfile(dest,[prefix '_preprocessing']),anatomy,fsldir,path);
        else
            bold=verified(row.preprocessed.bold,path); motion=verified(row.preprocessed.motion,path);
        end
        runs{i}=fitrun(row,path,bold,motion,fullfile(dest,[prefix '.feat']),fullfile(dest,[prefix '_design']),reference,expected);
    end
    context=activation_preprocessing.mb34_ffx_inputs('prepare_context',[runs{:}],reference,expected.contrasts);
    activation_preprocessing.ffx_engine('fit',context,fullfile(dest,'fixed_effects.gfeat'));
    olesen.writeJson(struct('status','COMPLETE','run_count',2,'contrast_count',15),fullfile(dest,'COMPLETE.json'));
    completed{end+1}=dest; %#ok<AGROW>
end
end
function run=fitrun(row,path,bold,motion,dest,work,ref,expected)
activation_preprocessing.support('mkdir',work); fsf=path(row.design_fsf); src=activation_preprocessing.firstlevel_fsf('inspect_fsf',fsf);
img=activation_preprocessing.nifti('info',bold); assert(numel(img.shape)==4 && isequal(img.shape(1:3),ref.shape) && max(abs(img.affine-ref.affine),[],'all')<=1e-4,'BOLD must be on MNI 2-mm grid');
units=[8 16 24]; scale=[1 .001 .000001]; u=find(units==img.timeUnit); assert(isscalar(u),'Unspecified BOLD time unit'); tr=img.pixdim(4)*scale(u);
hist=src.npts; n=img.shape(4); model=activation_preprocessing.native_fit('original_model',fsf,hist,tr); s=model.settings;
get=@(k)str2double(s(['fmri(' k ')'])); assert(get('paradigm_hp')==128 && get('temphp_yn')==1 && get('templp_yn')==0,'Unexpected temporal filter');
settings={'convolve','convolve_phase','gammasigma','gammadelay','tempfilt_yn'}; values=[2 0 3 6 1];
for j=1:6, for k=1:5, assert(get(sprintf('%s%d',settings{k},j))==values(k),'Unexpected archived HRF or EV filtering'); end; end
events={};
if has(row,'events'), events=cellfun(path,activation_preprocessing.support('seq',row.events),'UniformOutput',false); end
if has(row,'task_log')
    logfile=verified(row.task_log,path); rebuilt=activation_preprocessing.task_events('write_events',logfile,fullfile(work,'task_events'));
    if isempty(events), events=rebuilt; else
        for j=1:6, assert(isequal(activation_preprocessing.support('numeric',events{j}),activation_preprocessing.support('numeric',rebuilt{j})),'Archived and rebuilt event timings differ'); end
    end
end
restored=false;
if n~=hist
    assert(has(row,'restored_frame') && n==120 && hist==119 && abs(tr-2.23)<1e-4,'No supported frame restoration record');
    proof=row.restored_frame; f=path(proof.file); ev=activation_preprocessing.support('seq',proof.event_sha256);
    assert(strcmp(activation_preprocessing.verified_io('stable_sha256',f),proof.sha256) && numel(ev)==6,'Unverified private restoration evidence');
    p=olesen.readJson(f); assert(p.restored_source_index_one_based==100 && p.pulses==n && p.event_offset_seconds==0,'Unexpected restoration or event-time shift');
    for j=1:6, assert(strcmp(activation_preprocessing.verified_io('stable_sha256',events{j}),ev{j}),'Restoration event digest differs'); end
    restored=true;
end
conf=path(row.historical_confounds); prior=activation_preprocessing.motion('numeric_table',conf,hist);
origMotion=activation_preprocessing.motion('numeric_table',path(row.historical_motion),hist,6);
keep=activation_preprocessing.motion('motion_columns',prior,origMotion,conf);
newMotion=activation_preprocessing.motion('numeric_table',motion,n,6); basis=activation_preprocessing.firstlevel_confounds('friston24',newMotion,motion);
[names,w]=activation_preprocessing.mb34_ffx_inputs('read_contrasts',path(row.design_con));
[~,x]=activation_preprocessing.mb34_ffx_inputs('read_matrix',path(row.design_mat));
assert(isequal(names,activation_preprocessing.support('seq',expected.contrast_names)) && isequal(w(:,1:6),expected.contrasts) && all(w(:,7:end)==0,'all') && isequal(size(x),[hist 6+numel(keep)]),'Archived contrast family/design disagrees');
bindings=containers.Map('KeyType','char','ValueType','char');
for j=1:6, bindings(s(sprintf('fmri(custom%d)',j)))=events{j}; end
bindings(model.confounds)=conf;
if isKey(s,'fmri(alternative_mask)') && ~isempty(s('fmri(alternative_mask)')), bindings(s('fmri(alternative_mask)'))=path(row.alternative_mask); end
assert(endsWith(bold,'.nii.gz'),'Corrected source must be gzip-compressed'); staged=fullfile(work,sprintf('series_%04d_swra.nii.gz',row.series));
copyfile(bold,staged); assert(strcmp(activation_preprocessing.verified_io('stable_sha256',bold),activation_preprocessing.verified_io('stable_sha256',staged)),'Corrected source changed during staging');
plan=struct('original_fsf',fsf,'archive_design',x,'names',{names},'weights',w,'historical_rows',hist,'rows',n,'tr',tr,'restored',restored,...
    'nuisance',basis(:,keep),'confounds_key',model.confounds,'bindings',bindings);
[rendered,design,weights,r,proof]=activation_preprocessing.native_fit('prepare_native_fit',work,plan,staged,dest);
activation_preprocessing.support('command',{activation_preprocessing.support('binary','feat'),rendered},work,fullfile(work,'feat.log'));
activation_preprocessing.native_fit('wait_for_native_fit',dest);
a=activation_preprocessing.mb34_ffx_inputs('verify_fit_files',dest,ref); [~,fit]=activation_preprocessing.mb34_ffx_inputs('read_matrix',a.design_mat);
[fitnames,fitC]=activation_preprocessing.mb34_ffx_inputs('read_contrasts',a.design_con);
assert(activation_preprocessing.support('close',fit,design,2e-5,2e-5) && isequal(fitnames,names) && isequal(weights,fitC),'Fitted FEAT design differs');
assert(abs(str2double(strtrim(fileread(a.dof)))-(n-r-1))<1e-3,'Unexpected residual degrees of freedom');
olesen.writeJson(struct('motion_terms_one_based',keep,'design_rank',r,'nuisance_reparameterization',proof),fullfile(work,'model_checks.json'));
run=struct('run',row.run,'series',row.series,'assets',a,'contrast_names',{names},'corrected',dest);
end
function out=privatepath(root,relative)
assert(~isempty(relative)&&~java.io.File(relative).isAbsolute() && ~any(strcmp(regexp(relative,'[/\\]','split'),'..')),'Private input must be relative to data root');
out=activation_preprocessing.support('canon',fullfile(root,relative)); assert(startsWith(out,[root filesep]) && (isfile(out)||isfolder(out)),'Input absent or outside private root');
end
function p=verified(spec,path)
p=path(spec.path); assert(strcmp(activation_preprocessing.verified_io('stable_sha256',p),spec.sha256),'Source SHA-256 mismatch: %s',p);
end
function slug(s)
assert(ischar(s)&&~isempty(regexp(s,'^[A-Za-z0-9][A-Za-z0-9_-]*$','once')),'Invalid private cohort/participant pseudonym');
end
function flag=has(o,k)
flag=isfield(o,k)&&~isempty(o.(k));
end
