function path = checkedFile(folder,name)
% Verify every study file consumed from a fitted directory against native DONE.json.
folder = string(folder); name = string(name);
record = olesen.readJson(fullfile(folder,"DONE.json"));
key = matlab.lang.makeValidName(char(name));
path = fullfile(folder,name);
info = dir(path);
assert(isscalar(info) && ~info.isdir && isfield(record.files,key) && isfield(record.sha256,key) ...
    && double(info.bytes)==double(record.files.(key)), ...
    'ppi_followup:Binding','Missing file or DIFFERENT byte count in native receipt: %s',name);
assert(strcmpi(olesen.sha256(path),string(record.sha256.(key))), ...
    'ppi_followup:Binding','File hash differs from fitted input receipt: %s',name);
end
