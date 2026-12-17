function h = hash_bytes(bytes)
% Hash a byte vector, or UTF-8 text, without saving it to the working directory.
if isstring(bytes) || ischar(bytes), bytes = unicode2native(char(bytes),'UTF-8'); end
md = java.security.MessageDigest.getInstance('SHA-256');
md.update(typecast(uint8(bytes(:)), 'int8'));
h = lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
