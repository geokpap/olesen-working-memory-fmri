function key = fileKey(paths, settings)
paths=cellstr(string(paths(:)));
records=cell(numel(paths),2);
for i=1:numel(paths)
    records{i,1}=canonicalPath(paths{i});
    records{i,2}=char(olesen.sha256(paths{i}));
end
md=java.security.MessageDigest.getInstance('SHA-256');
bytes=unicode2native(jsonencode({settings,records}),'UTF-8');
md.update(typecast(uint8(bytes),'int8')); raw=typecast(md.digest(),'uint8');
key=lower(reshape(dec2hex(raw,2).',1,[]));
end
