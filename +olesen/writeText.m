function writeText(text,path)
% Commit UTF-8 text using a same-directory temporary file.
path=char(path); folder=fileparts(path);
if isempty(folder), folder=pwd; elseif ~isfolder(folder), mkdir(folder); end
tmp=tempname(folder);
cleanup=onCleanup(@() removeTemp(tmp));
fid=fopen(tmp,'wb'); assert(fid>=0,'Cannot write %s',tmp);
try
    bytes=unicode2native(char(text),'UTF-8');
    assert(fwrite(fid,bytes,'uint8')==numel(bytes),'Short write at %s',tmp);
catch ex
    fclose(fid); rethrow(ex);
end
assert(fclose(fid)==0,'Cannot flush %s',tmp);
[ok,msg]=movefile(tmp,path,'f'); assert(ok,'%s',msg);
end
function removeTemp(path)
if isfile(path), delete(path); end
end
