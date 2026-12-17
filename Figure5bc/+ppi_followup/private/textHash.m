function h=textHash(s)
d=java.security.MessageDigest.getInstance('SHA-256');
d.update(typecast(uint8(unicode2native(char(s),'UTF-8')),'int8'));
h=lower(string(reshape(dec2hex(typecast(d.digest(),'uint8'),2).',1,[])));
end
