function out = firstlevel_fsf(action,varargin)
% Parse literal FEAT specifications without running Tcl; only rebind selected settings.
switch char(action)
    case 'parse_fsf', out=readLiteral(varargin{1});
    case 'inspect_fsf', out=inspect(readLiteral(varargin{1}));
    case 'prepare_fsf', out=prepare(varargin{:});
    case 'quote', out=quote(varargin{1});
    case 'patch'
        % Rebind an already active setting, preserving all other source lines.
        [~,lines,locations]=readLiteral(varargin{1}); out=patch(lines,locations,varargin{2});
    otherwise, error('Unknown FSF operation %s',action);
end
end
function [v,lines,index]=readLiteral(path)
fid=fopen(path,'rb'); assert(fid>=0,'Cannot read FSF.'); closeFile=onCleanup(@() fclose(fid));
text=native2unicode(fread(fid,inf,'*uint8').','UTF-8');
assert(~any(text==0),'NUL in FSF.');
lines=regexp(text,'[^\r\n]*(?:\r\n|\r|\n)|[^\r\n]+$','match');
keys={}; vals={}; rows=[];
for i=1:numel(lines)
    line=regexprep(lines{i},'[\r\n]+$',''); l=strtrim(line);
    if isempty(l)||startsWith(l,'#'), continue; end
    g=regexp(line,'^[ \t]*set[ \t]+([A-Za-z_]\w*(?:\([\w.+-]+\))?)[ \t]+(.*)$','tokens','once');
    assert(~isempty(g),'Malformed FSF line %d.',i);
    key=g{1}; val=strtrim(g{2});
    if numel(val)>=2 && val(1)=='"' && val(end)=='"'
        val=val(2:end-1); assert(~isempty(regexp(['@' val],'^@(?:[^"\\$\[\]]|\\["\\$\[\]])*$','once')),'Invalid quoted Tcl literal.');
        val=regexprep(val,'\\(["\\$\[\]])','$1');
    elseif numel(val)>=2 && val(1)=='{' && val(end)=='}'
        val=val(2:end-1); assert(~any(ismember(val,'{}\')),'Invalid Tcl brace literal.');
    else
        assert(~isempty(regexp(val,'^[^\s$\[\]{}"\\;]+$','once')),'Expected literal Tcl value.');
    end
    keys{end+1}=key; vals{end+1}=val; rows(end+1)=i; %#ok<AGROW>
end
assert(numel(unique(keys))==numel(keys),'Duplicate FSF setting.');
v=containers.Map(keys,vals);
if nargout>=3, index=containers.Map(keys,num2cell(rows)); end
end
function value=setting(v,key,default)
if isKey(v,key), value=v(key); else, value=default; end
end
function x=num(v,key,default,integer)
x=str2double(setting(v,['fmri(' key ')'],num2str(default))); assert(isfinite(x),'Missing or invalid %s.',key);
if integer, assert(x==fix(x),'Expected integer %s.',key); end
end
function meta=inspect(v)
assert(num(v,'level',NaN,true)==1 && num(v,'multiple',1,true)==1,'Expected a single first-level input.');
keys=v.keys; inputs=keys(~cellfun('isempty',regexp(keys,'^feat_files\(\d+\)$','once')));
assert(isequal(inputs,{'feat_files(1)'}) && ~isempty(v('feat_files(1)')),'Expected one FEAT input.');
n=num(v,'npts',NaN,true); d=num(v,'ndelete',NaN,true); tr=num(v,'tr',NaN,false);
assert(n>d && d>=0 && tr>0,'Invalid acquisition timing.');
active=num(v,'confoundevs',0,true); assert(ismember(active,[0 1]),'Invalid confound flag.');
cn=keys(~cellfun('isempty',regexp(keys,'^confoundev_files\(\d+\)$','once')));
assert(all(strcmp(cn,'confoundev_files(1)')),'Unexpected nuisance files.');
conf=''; if active, conf=setting(v,'confoundev_files(1)',''); assert(~isempty(conf),'Missing nuisance input.'); end
meta=struct('bold',v('feat_files(1)'),'confounds',conf,'TR',tr,'npts',n,'ndelete',d, ...
    'analysis',num(v,'analysis',NaN,true),'settings',v);
end
function out=quote(value)
value=char(value); assert(~any(ismember(double(value),[0 10 13])),'Invalid multiline Tcl path.');
for c=['\' '"' '$' '[' ']'], value=strrep(value,c,['\' c]); end
out=['"' value '"'];
end
function text=patch(lines,index,replacements)
keys=replacements.keys;
for j=1:numel(keys)
    k=keys{j}; assert(isKey(index,k),'Missing FSF setting %s.',k); i=index(k);
    lead=regexp(lines{i},'^[ \t]*set[ \t]+\S+[ \t]+','match','once');
    eol=regexp(lines{i},'(?:\r\n|\r|\n)$','match','once');
    lines{i}=[lead replacements(k) eol];
end
text=[lines{:}];
end
function path=resolve(value,template,bindings)
if isa(bindings,'containers.Map') && isKey(bindings,value)
    path=char(bindings(value)); assert(java.io.File(path).isAbsolute(),'Use absolute explicit input bindings.');
elseif java.io.File(value).isAbsolute(), path=value;
else, path=fullfile(fileparts(template),value);
end
actual={path};
if ~endsWith(path,{'.nii','.nii.gz'}), actual=[actual {[path '.nii'],[path '.nii.gz']}]; end
actual=actual(cellfun(@isfile,actual));
actual=unique(cellfun(@(n) char(java.io.File(n).getCanonicalPath()),actual,'UniformOutput',false));
assert(numel(actual)==1,'Missing or ambiguous FSF input %s.',value); path=actual{1};
end
function r=prepare(template,outFsf,outFeat,bold,nuisance,tr,frames,bindings,restored,kept)
if nargin<9, restored=false; end
if nargin<10, kept=[]; end
template=char(java.io.File(template).getCanonicalPath()); outFsf=char(java.io.File(outFsf).getCanonicalPath());
outFeat=char(java.io.File(outFeat).getCanonicalPath()); sourceHash=olesen.sha256(template);
[v,lines,index]=readLiteral(template); meta=inspect(v);
assert(endsWith(outFsf,'.fsf') && endsWith(outFeat,'.feat') && ~isfile(outFsf) && ~isfolder(outFeat),'New .fsf and .feat outputs required.');
assert(ismember(meta.analysis,[3 7]) && meta.ndelete==0 && (frames==meta.npts || (restored && frames==120 && meta.npts==119)) && tr>0 && isfinite(tr));
disabled={'mc','st','bet_yn','regunwarp_yn','unwarp_yn','smooth','motionevs','evs_vox','evs_vox_yn'};
for i=1:numel(disabled), assert(num(v,disabled{i},0,false)==0,'Unsupported active preprocessing setting %s.',disabled{i}); end
keys=v.keys;
for i=1:numel(keys)
    k=keys{i}; if ~strcmp(k,'fmri(outputdir)') && ~isempty(v(k))
        assert(isempty(regexpi(k,'(?:output|work|temp|log)_?dir','once')),'Unreviewed output path.');
    end
end
assert(isfile(bold) && any(endsWith(string(bold),[".nii" ".nii.gz"])),'Expected corrected NIfTI.');
bold=char(java.io.File(bold).getCanonicalPath());
repl=containers.Map({'feat_files(1)','fmri(outputdir)','fmri(tr)'},{quote(bold),quote(outFeat),sprintf('%.12g',tr)});
if frames~=meta.npts, repl('fmri(npts)')=num2str(frames); end
if isKey(v,'fmri(overwrite_yn)'), repl('fmri(overwrite_yn)')='0'; end
for name={'reginitial_highres_yn','reghighres_yn','regstandard_yn'}
    if num(v,name{1},0,false)~=0, repl(['fmri(' name{1} ')'])='0'; end
end
conf=[];
if ~isempty(meta.confounds)
    prior=resolve(meta.confounds,template,bindings); assert(isfile(nuisance),'Expected corrected nuisance.');
    a=readmatrix(prior,'FileType','text'); b=readmatrix(nuisance,'FileType','text');
    assert(~isempty(a)&&~isempty(b)&&all(isfinite(a),'all')&&all(isfinite(b),'all'));
    width=size(a,2);
    if ~isempty(kept)
        kept=kept(:).'; assert(isequal(kept,unique(kept)) && all(ismember(kept,1:width))); width=numel(kept);
    end
    assert(size(a,1)==meta.npts && isequal(size(b),[frames width]),'Corrected nuisance dimensions differ.');
    nuisance=char(java.io.File(nuisance).getCanonicalPath());
    repl('confoundev_files(1)')=quote(nuisance);
    conf=struct('original',prior,'corrected',nuisance,'shape',size(b),'sha256',olesen.sha256(nuisance));
else
    assert(isempty(nuisance),'Inactive nuisance binding supplied.');
end
count=num(v,'evs_orig',NaN,true); assert(count>0);
assets=cell(0,3);
for j=1:count
    shape=num(v,sprintf('shape%d',j),NaN,true); assert(ismember(shape,[0 1 2 3 4 10]));
    if ismember(shape,[2 3])
        k=sprintf('fmri(custom%d)',j); source=resolve(v(k),template,bindings);
        [~,base,ext]=fileparts(source); assets(end+1,:)={k,source,sprintf('ev_%03d_%s%s',j,base,ext)}; %#ok<AGROW>
    end
end
k='fmri(alternative_mask)';
if ~isempty(setting(v,k,''))
    source=resolve(v(k),template,bindings); [~,base,ext]=fileparts(source);
    assets(end+1,:)={k,source,['analysis_mask_' base ext]};
end
assert(isempty(setting(v,'fmri(alternative_example_func)','')),'Alternate example image unsupported.');
[parent,stem]=fileparts(outFsf); if ~isfolder(parent), mkdir(parent); end
assetDir=fullfile(parent,[stem '_inputs']); records=struct('source',{},'path',{},'sha256',{},'setting',{});
if ~isempty(assets), assert(~isfolder(assetDir),'Inputs directory already exists.'); mkdir(assetDir); end
for j=1:size(assets,1)
    p=assets{j,2}; target=fullfile(assetDir,assets{j,3}); before=olesen.sha256(p); copyfile(p,target);
    assert(strcmp(olesen.sha256(target),before)&&strcmp(olesen.sha256(p),before),'Snapshot mismatch.');
    repl(assets{j,1})=quote(target);
    records(end+1)=struct('source',p,'path',target,'sha256',before,'setting',assets{j,1}); %#ok<AGROW>
end
olesen.writeText(patch(lines,index,repl),outFsf); after=readLiteral(outFsf);
for i=1:numel(keys)
    k=keys{i}; if ~isKey(repl,k), assert(strcmp(after(k),v(k)),'Unrelated FSF setting changed.'); end
end
assert(strcmp(olesen.sha256(template),sourceHash),'Source template changed.');
r=struct('template',template,'template_sha256',sourceHash,'output_fsf',outFsf, ...
    'output_fsf_sha256',olesen.sha256(outFsf),'output_feat',outFeat,'BOLD',bold,'TR_seconds',tr, ...
    'frames',frames,'original_TR_seconds',meta.TR,'original_ndelete',meta.ndelete,'confounds',conf,'assets',records);
end
