function value = readJson(path)
% Read UTF-8 JSON bytes without requesting a read past the end of the file.
fid = fopen(path,'rb');
assert(fid >= 0,'Cannot open %s for reading.',char(path));
closeFile = onCleanup(@() fclose(fid));
assert(fseek(fid,0,'eof') == 0,'Cannot seek to the end of %s.',char(path));
fileBytes = ftell(fid);
assert(fileBytes >= 0 && fseek(fid,0,'bof') == 0,'Cannot measure or rewind %s.',char(path));
[raw,count] = fread(fid,fileBytes,'*uint8');
assert(count == fileBytes,'Short read in %s.',char(path));
assert(fseek(fid,0,'eof') == 0 && ftell(fid) == fileBytes, ...
    'File size changed while reading %s.',char(path));
value = jsondecode(native2unicode(raw.','UTF-8'));
end
