function results=task_design(sourceFeat,taskLog,sourceBold,sourceNuisance,out)
% Rebuild design.fsf, design.mat, design.con for the six manuscript task EVs.
sourceFeat=canon(sourceFeat); out=canon(out); sourceNuisance=canon(sourceNuisance); sourceBold=canon(sourceBold);
fsf=fullfile(sourceFeat,'design.fsf'); original=activation_preprocessing.firstlevel_fsf('inspect_fsf',fsf);
assert(original.ndelete==0 && ~isfolder(out) && ~isfile(out),'New output and time origin required.');
assert(isfile(taskLog) && isfile(sourceBold) && isfile(sourceNuisance));
mkdir(out); paths=activation_preprocessing.task_events('write_events',taskLog,fullfile(out,'events'));
updates=containers.Map('KeyType','char','ValueType','char'); coverage=struct();
quote=@(p) activation_preprocessing.firstlevel_fsf('quote',p);
duration=original.npts*original.TR;
for i=1:6
    x=readmatrix(paths{i},'FileType','text'); assert(size(x,2)==3 && all(x(:,1)>=0) && any(x(:,1)<duration));
    [~,name]=fileparts(paths{i}); coverage.(name)=struct('number',size(x,1),'ending_after_acquisition',sum(sum(x(:,1:2),2)>duration));
    updates(sprintf('fmri(custom%d)',i))=quote(paths{i});
end
nuisance=fullfile(out,'source_nuisance.txt'); copyfile(sourceNuisance,nuisance);
updates('fmri(outputdir)')=quote(fullfile(out,'source_model.feat')); updates('feat_files(1)')=quote(sourceBold);
updates('confoundev_files(1)')=quote(nuisance);
olesen.writeText(activation_preprocessing.firstlevel_fsf('patch',fsf,updates),fullfile(out,'design.fsf'));
olesen.writeJson(coverage,fullfile(out,'event_coverage.json'));
log=olesen.runCommand({'feat_model',fullfile(out,'design'),nuisance},out);
olesen.writeText(log,fullfile(out,'feat_model.log'));
X=vest(fullfile(out,'design.mat')); con=fullfile(out,'design.con'); C=vest(con);
prior=vest(fullfile(sourceFeat,'design.mat')); expected=olesen.readJson(fullfile(fileparts(mfilename('fullpath')),'contrasts.json'));
names=regexp(fileread(con),'(?m)^/ContrastName\d+[ \t]+([^\r\n]+)','tokens');
names=string(cellfun(@(s) strtrim(s{1}),names,'UniformOutput',false));
assert(isequal(names(:),string(expected.contrast_names(:))) && isequal(size(C),[15 size(X,2)]));
assert(isequal(C(:,1:6),expected.contrasts) && ~any(C(:,7:end),'all'),'Wrong contrast weights.');
assert(max(abs(C-C*pinv(X)*X),[],'all')<1e-7,'Task contrast is not estimable.');
assert(isequal(size(prior),size(X)) && all(abs(prior(:,7:end)-X(:,7:end))<=1e-6+1e-5*abs(X(:,7:end)),'all'),'Nuisance design changed.');
results=struct('out',out,'events',{paths},'coverage',coverage);
end
function x=vest(path)
s=fileread(path); split=regexp(s,'(?m)^/Matrix[ \t]*\r?\n','end','once'); assert(~isempty(split));
rows=regexp(strtrim(s(split+1:end)),'\r?\n','split'); v=cellfun(@(r) sscanf(r,'%f').',rows,'UniformOutput',false);
x=vertcat(v{:}); assert(all(isfinite(x),'all'));
end
function p=canon(p)
p=char(java.io.File(p).getCanonicalPath());
end
