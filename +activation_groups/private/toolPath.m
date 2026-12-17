function p = toolPath(name)
% FSLDIR preference prevents collision with Graphviz's 'cluster' command.
fs=getenv('FSLDIR'); names={name};
if strcmp(name,'fsl-cluster'), names{2}='cluster'; end
if ~isempty(fs)
    for leaf={'share/fsl/bin','bin'}
        for i=1:numel(names)
            f=fullfile(fs,leaf{1},names{i}); if isfile(f), p=f; return; end
        end
    end
end
[status,found]=system(['command -v ' olesen.shquote(name)]);
assert(status==0,'FSL executable unavailable: %s',name);
p=strtrim(found);
end
