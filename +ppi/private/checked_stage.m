function ok=checked_stage(folder,signature)
ok=false;
if ~isfolder(folder),return;end
file=fullfile(folder,'.ppi_complete.json');
assert(isfile(file),'Existing stage is incomplete. Keep its contents for inspection and use a fresh output folder.');
r=jsondecode(fileread(file));
assert(strcmp(r.signature,signature),'Checkpoint identity differs.');
native=olesen.readJson(fullfile(folder,'DONE.json'));
assert(strcmp(native.signature,signature),'Interoperability receipt identity differs.');
for j=1:numel(r.files)
    f=fullfile(folder,r.files(j).path);st=dir(f);
    key=matlab.lang.makeValidName(r.files(j).path);
    assert(isfield(native.files,key) && native.files.(key)==r.files(j).size ...
        && isfield(native.sha256,key) && strcmpi(native.sha256.(key),r.files(j).sha256),'Different receipt for %s.',f);
    assert(isscalar(st) && st.bytes==r.files(j).size && strcmpi(olesen.sha256(f),r.files(j).sha256), ...
        'Modified stage output: %s.',f);
end
ok=true;
end
