function varargout=native_fit(action,varargin)
switch action
    case 'original_model', varargout{1}=original(varargin{:});
    case 'model_design', [varargout{1:3}]=realize(varargin{:});
    case 'prepare_native_fit', [varargout{1:5}]=prepare(varargin{:});
    case 'report_text', varargout{1}=reporttext(varargin{1});
    case 'wait_for_native_fit', wait(varargin{1});
    otherwise, error('Unknown native fit action');
end
end
function model=original(path,rows,tr)
model=activation_preprocessing.firstlevel_fsf('inspect_fsf',path); s=model.settings; get=@(key)str2double(s(['fmri(' key ')']));
assert(model.npts==rows && model.ndelete==0 && abs(model.TR-tr)<1e-4 && ~isempty(model.confounds),'Archived frame/TR/nuisance settings differ');
assert(get('evs_orig')==6 && get('evs_real')==6 && get('prewhiten_yn')==1 && get('motionevs')==0,'Unexpected task/FILM settings');
titles={'controllearn','controlrecall','wm3learn','wm3recall','wm5learn','wm5recall'};
for j=1:6
    assert(strcmp(regexprep(lower(s(sprintf('fmri(evtitle%d)',j))),'[^a-z0-9]',''),titles{j}) && ...
        get(sprintf('deriv_yn%d',j))==0 && get(sprintf('shape%d',j))==3,'Unexpected EV order, derivatives, or EV shape');
end
ks=keys(s); orth=ks(startsWith(ks,'fmri(ortho')); assert(all(cellfun(@(k)str2double(s(k))==0,orth)),'Unexpected task orthogonalization');
end
function [x,n,c]=realize(fsf,nuisance,work)
[~,stem]=fileparts(fsf);
activation_preprocessing.support('command',{activation_preprocessing.support('binary','feat_model'),stem,nuisance},work,fullfile(work,[stem '_feat_model.log']));
[~,x]=activation_preprocessing.mb34_ffx_inputs('read_matrix',fullfile(work,[stem '.mat']));
[n,c]=activation_preprocessing.mb34_ffx_inputs('read_contrasts',fullfile(work,[stem '.con']));
end
function [fsf,full,c,r,proof]=prepare(work,plan,bold,dest)
bindings=containers.Map('KeyType','char','ValueType','char'); ks=keys(plan.bindings); eq=@(x,y)activation_preprocessing.support('close',x,y,2e-5,2e-5);
for j=1:numel(ks)
    key=ks{j}; old=plan.bindings(key); [~,n,e]=fileparts(old); target=fullfile(work,sprintf('input_%02d_%s%s',j,n,e));
    digest=activation_preprocessing.verified_io('stable_sha256',old); copyfile(old,target);
    assert(strcmp(digest,activation_preprocessing.verified_io('stable_sha256',target)),'Changed asset on staging'); bindings(key)=target;
end
nuisance=bindings(plan.confounds_key);
[x,n,w]=configure(fullfile(work,'review.fsf'),fullfile(work,'review.feat'),nuisance,plan.historical_rows,[]);
assert(eq(x,plan.archive_design) && isequal(n,plan.names) && isequal(w,plan.weights),'Historical model replay did not reproduce archived design');
nuisance=fullfile(work,'corrected_nuisance.txt'); activation_preprocessing.support('matrix',nuisance,plan.nuisance,'%.17g');
fsf=fullfile(work,'native_taskdefined.fsf'); [full,n,c]=configure(fsf,dest,nuisance,plan.rows,[]);
assert(isequal(n,plan.names) && isequal(c,w) && isequal(size(full),[plan.rows size(w,2)]),'Corrected dimensions or contrasts changed');
if ~plan.restored, assert(eq(full(:,1:6),x(:,1:6)),'Corrected task EVs changed'); end
r=rank(full); proof=[];
if r<size(full,2)
    keep=activation_preprocessing.mb12_rank('reduce_nuisance_basis',full(:,7:end));
    assert(~isempty(keep) && numel(keep)<size(full,2)-6,'No verified nuisance-only rank remedy');
    nuisance=fullfile(work,'corrected_nuisance_retained.txt'); activation_preprocessing.support('matrix',nuisance,plan.nuisance(:,keep),'%.17g');
    fsf=fullfile(work,'reduced_taskdefined.fsf'); [reduced,n,weights]=configure(fsf,dest,nuisance,plan.rows,keep);
    assert(isequal(n,plan.names)); proof=activation_preprocessing.mb12_rank('verify_design_equivalence',full,c,reduced,weights,6);
    proof.retained_nuisance_columns_one_based=keep; full=reduced; c=weights; r=rank(full);
end
assert(r==size(full,2) && r==rank(activation_preprocessing.mb12_rank('unit_columns',full)) && max(abs(c-c*pinv(full)*full),[],'all')<1e-7 && plan.rows-r-1>0,'Corrected design is not estimable');
    function [x,n,c]=configure(path,out,conf,frames,kept)
        activation_preprocessing.firstlevel_fsf('prepare_fsf',plan.original_fsf,path,out,bold,conf,plan.tr,frames,bindings,plan.restored,kept);
        [x,n,c]=realize(path,conf,work);
    end
end
function text=reporttext(path)
raw=fileread(path); [~,name,e]=fileparts(path);
if strcmp([name e],'report.html')
    token=regexpi(raw,'(?s)<!--\s*runningstart\s*-->(.*?)<!--\s*runningstop\s*-->','tokens','once');
    if ~isempty(token), raw=token{1}; end
end
raw=regexprep(raw,'(?s)<!--.*?-->',''); raw=regexprep(raw,'(?i)</?(?:br|hr|p|div|pre|li|td|tr|h[1-6])\>[^>]*>',newline);
text=regexprep(raw,'<[^>]*>',''); html={'&lt;','<';'&gt;','>';'&quot;','"';'&#39;','''';'&nbsp;',' ';'&amp;','&'};
for i=1:size(html,1), text=strrep(text,html{i,1},html{i,2}); end
end
function wait(out)
start=tic; retry='Error during MISCMATHS::pinv using dc, attempting once more with std.';
fatal='(?im)^\s*(?:error\>|child process exited abnormally\>|fatal error\>|segmentation fault\>)';
while toc(start)<1800
    retried=false; log=fullfile(out,'report_log.html'); done=fullfile(out,'report.html');
    if isfile(log)
        txt=regexp(reporttext(log),'\r?\n','split'); existed=strcmp(strtrim(txt),retry); retried=any(existed); other=strjoin(txt(~existed),newline);
        assert(isempty(regexp(other,fatal,'once')),'FEAT reported a fatal error: %s',log);
    end
    if isfile(done)
        txt=reporttext(done); assert(isempty(regexp(txt,fatal,'once')),'FEAT reported a fatal error');
        finished=isempty(regexpi(txt,'\<still\s+running\>','once')) && ~isempty(regexpi(txt,'(?m)^\s*(?:FEAT\s+)?Finished(?:\s+at\>.*)?[.!]?\s*$','once'));
        if finished && (~retried || ~isempty(activation_preprocessing.firstlevel_completion(out,fullfile(out,'design.fsf')))), return; end
    end
    pause(5);
end
error('Could not verify FEAT completion within 1800 s: %s',out);
end
