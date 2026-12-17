function text = logText(path, digest)
% SHA-256 operates on unmodified source bytes, including the original line endings.
fid = fopen(path,'rb'); assert(fid>=0,'Cannot open source log: %s',path);
closer = onCleanup(@() fclose(fid)); %#ok<NASGU>
bytes = fread(fid,Inf,'*uint8');
if nargin>1 && strlength(digest)>0
    hash = java.security.MessageDigest.getInstance('SHA-256');
    hash.update(typecast(bytes,'int8'));
    actual = lower(reshape(dec2hex(typecast(hash.digest(),'uint8'),2).',1,[]));
    assert(strcmpi(actual,digest),'SHA-256 mismatch for supplied log.');
end
if numel(bytes)>=3 && isequal(bytes(1:3),uint8([239;187;191])), bytes=bytes(4:end); end
text = native2unicode(bytes.','UTF-8');
end
