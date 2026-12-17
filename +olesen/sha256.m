function hex = sha256(path)
% Hash every on-disk byte of a regular file, streaming large images in blocks.
fid = fopen(path,'rb');
assert(fid >= 0,'Cannot open %s for reading.',char(path));
closeFile = onCleanup(@() fclose(fid));
assert(fseek(fid,0,'eof') == 0,'Cannot seek to the end of %s.',char(path));
fileBytes = ftell(fid);
assert(fileBytes >= 0 && fseek(fid,0,'bof') == 0,'Cannot measure or rewind %s.',char(path));
md = javaMethod('getInstance','java.security.MessageDigest','SHA-256');
remaining = fileBytes;
while remaining > 0
    requested = min(remaining,1024*1024);
    [chunk,count] = fread(fid,requested,'*uint8');
    assert(count == requested,'Short read in %s at byte %.0f.',char(path),fileBytes-remaining);
    md.update(typecast(chunk,'int8'));
    remaining = remaining-count;
end
assert(fseek(fid,0,'eof') == 0 && ftell(fid) == fileBytes, ...
    'File size changed while hashing %s.',char(path));
hex = lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
