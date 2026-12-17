function result=corrected_ppi_inputs(action,input)
% 'roster': validate window/run assignments. 'bind': check and hash one FEAT row.
switch lower(action)
    case 'roster'
        f=pathabs(input); t=olesen.readTsv(f); required={'cohort','participant','visit','run','feat_dir'};
        assert(isequal(t.Properties.VariableNames,required),'Run roster header is not the five documented columns.');
        t.cohort=string(t.cohort);t.participant=string(t.participant);
        t.visit=str2double(string(t.visit));t.run=str2double(string(t.run));t.feat_dir=string(t.feat_dir);
        assert(all(ismember(t.cohort,["ALL","MB34","MB12"])) && all(ismember(t.visit,[1,2])) && all(ismember(t.run,[1,2])));
        assert(all(cellfun(@(s)~isempty(regexp(s,'^[A-Za-z0-9][A-Za-z0-9_-]{0,63}$','once')),cellstr(t.participant))));
        assert(height(unique(t(:,1:4),'rows'))==height(t),'Duplicate cohort/participant/visit/run.');
        counts=[17,22,21];groups=["ALL","MB34","MB12"];
        for j=1:3
            sub=t(t.cohort==groups(j),:); people=unique(sub.participant);
            assert(numel(people)==counts(j) && height(sub)==4*counts(j),'Incomplete manuscript roster.');
            for who=people.'
                sel=sub.participant==who;assert(sum(sel)==4 && numel(unique(sub.feat_dir(sel)))==4,'Repeated or missing run.');
            end
        end
        assert(isempty(intersect(t.participant(t.cohort=="ALL"),t.participant(t.cohort~="ALL"))),'Diagnostic groups overlap.');
        for j=1:height(t),t.feat_dir(j)=pathabs(t.feat_dir(j),fileparts(f));assert(isfolder(t.feat_dir(j)));end
        files=unique(t.feat_dir);
        for j=1:numel(files)
            sub=t(t.feat_dir==files(j),:);
            assert(numel(unique(sub.participant))==1 && numel(unique(sub.run))==1 && numel(unique(sub.cohort))==height(sub), ...
                'A physical run is duplicated within a cohort or maps to conflicting participant/run labels.');
        end
        result=sortrows(t,{'cohort','participant','visit','run'});
    case 'bind'
        result=bind(input);
    otherwise,error('Use roster or bind.');
end
end

function r=bind(row)
c=ppi_config();folder=pathabs(row.feat_dir);
f={'design.fsf','design.mat','design.con','mask.nii.gz','filtered_func_data.nii.gz'};
[options,evidence]=optionsFromFit(folder);f{end+1}=evidence;
hashes=strings(numel(f),1);
for j=1:numel(f),hashes(j)=olesen.sha256(fullfile(folder,f{j}));end
s=containers.Map('KeyType','char','ValueType','char');
matches=regexp(fileread(fullfile(folder,'design.fsf')),'(?m)^\s*set[ \t]+(\S+)[ \t]+([^\r\n]*)','tokens');
for j=1:numel(matches),s(matches{j}{1})=strtrim(strip(strtrim(matches{j}{2}),'both','"'));end
D=vestMatrix(fullfile(folder,'design.mat'));[con,header]=vestMatrix(fullfile(folder,'design.con'));
names=regexp(header,'(?m)^/ContrastName(\d+)[ \t]+([^\r\n]+)','tokens');
order=cellfun(@(v)str2double(v{1}),names); [order,ind]=sort(order); assert(isequal(order(:),(1:15)'));
textNames=string(cellfun(@(v)strtrim(v{2}),names(ind),'UniformOutput',false));
assert(isequal(textNames(:),c.names) && isequal(size(con),[15,size(D,2)]) && isequal(con(:,1:6),c.weights) && ~any(any(con(:,7:end))), ...
    'Original 15 contrast names, order and weights are required.');
titles=["controllearn","controlrecall","wm3learn","wm3recall","wm5learn","wm5recall"];
for j=1:6
    title=regexprep(lower(s(sprintf('fmri(evtitle%d)',j))),'[^a-z0-9]','');
    assert(title==titles(j) && str2double(s(sprintf('fmri(deriv_yn%d)',j)))==0,'Task order/derivative state differs.');
end
num=@(k)str2double(s(['fmri(' k ')']));tr=num('tr');
assert(tr>0 && isfinite(tr) && num('npts')==size(D,1) && num('ndelete')==0 && num('prewhiten_yn')==1 ...
    && num('temphp_yn')==1 && num('paradigm_hp')==128,'Temporal filter, TR, npts or prewhitening differs.');
h=ppi_nifti('header',fullfile(folder,'filtered_func_data.nii.gz'));checkgrid(h);
unit=bitand(uint8(h.units),uint8(56));
switch unit,case 8,scale=1;case 16,scale=.001;case 24,scale=1e-6;otherwise,error('NIfTI time unit missing.');end
assert(numel(h.dims)==4 && h.dims(4)==size(D,1) && abs(h.pixdim(5)*scale-tr)<1e-4,'BOLD timing differs from native design.');
[mask,mh]=ppi_nifti('read',fullfile(folder,'mask.nii.gz'));checkgrid(mh);
assert(all(mask(:)>=0) && any(mask(:)>0));clear mask;
r=struct('source',folder,'design',D,'weights',c.weights,'tr',tr,'highpass',128,'options',{options}, ...
    'files',{f},'hashes',hashes,'signature',hash_bytes(join(hashes,"|")));
end

function [m,h]=vestMatrix(path)
text=fileread(path);parts=regexp(text,'(?m)^/Matrix\s*\r?\n','split');assert(numel(parts)==2);
h=parts{1};n=str2double(regexp(h,'(?m)^/NumWaves\s+(\d+)','tokens','once'));
assert(isfinite(n)&&n>0);m=sscanf(parts{2},'%f');assert(mod(numel(m),n)==0);
m=reshape(m,n,[]).';assert(all(isfinite(m(:))));
end

function [options,source]=optionsFromFit(folder)
tokens={};
for f={'stats/logfile','report_log.html'}
    source=f{1};path=fullfile(folder,source);
    if ~isfile(path),continue;end
    lines=regexp(fileread(path),'\r?\n','split');
    for j=1:numel(lines)
        txt=regexprep(lines{j},'<[^>]*>','');txt=strrep(txt,'&quot;','"');txt=strrep(txt,'&amp;','&');
        line=regexp(txt,'(?:^|/|\s)film_gls\s+(.+)$','tokens','once');
        if ~isempty(line)
            tokens=regexp(line{1},'(?:"[^"]*"|''[^'']*''|[^\s"'']+)+','match');break;
        end
    end
    if ~isempty(tokens),break;end
end
if isempty(tokens)
    source='DIRECT_FILM_COMMAND.json';proof=jsondecode(fileread(fullfile(folder,source)));
    assert(proof.reuse_of_already_filtered_BOLD);a=string(proof.argv(:));[~,name]=fileparts(a(1));assert(name=="film_gls");tokens=cellstr(a(2:end));
end
tokens=regexprep(tokens,'["'']','');arg=string(tokens(:));data=arg(startsWith(arg,'--in='));
assert(isscalar(data)&&~isempty(regexp(char(data),'(?:=|/)filtered_func_data(?:\.nii\.gz)?$','once')),'FILM did not read filtered BOLD.');
drop=startsWith(arg,'--in=')|startsWith(arg,'--rn=')|startsWith(arg,'--con=')|startsWith(arg,'--pd=');
options=cellstr(arg(~drop)).';
assert(sum(startsWith(options,'--thr='))==1 && all(cellfun(@(t)~isempty(regexp(t,'^(--sa|--(?:thr|ms)=[0-9.eE+-]+)$','once')),options)),'Unexpected native FILM settings.');
end
