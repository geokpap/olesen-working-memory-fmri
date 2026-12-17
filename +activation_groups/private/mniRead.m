function [a, reference] = mniRead(path, headerOnly)
% Load a scalar 3-D image on the native FSL 2-mm MNI grid, including scaling.
% headerOnly also accepts 4-D residual images and skips decompression into RAM.
if nargin < 2, headerOnly = false; end
work = tempname; mkdir(work); clean = onCleanup(@() rmdir(work,'s')); %#ok<NASGU>
path = char(path);
if endsWith(path,'.gz'), files = gunzip(path,work); plain = files{1}; else, plain = path; end
order = 'ieee-le';
id = fopen(plain,'r',order); assert(id >= 0,'Cannot open %s',path);
if fread(id,1,'int32=>double') ~= 348
    fclose(id); order = 'ieee-be'; id = fopen(plain,'r',order);
    assert(id >= 0,'Cannot open %s',path);
end
closing = onCleanup(@() fclose(id)); %#ok<NASGU>
fseek(id,0,'bof'); assert(fread(id,1,'int32=>double')==348,'Expected a NIfTI-1 file: %s',path);
fseek(id,344,'bof'); magic = fread(id,4,'uint8=>uint8')';
assert(isequal(magic,uint8([110,43,49,0])),'Expected single-file NIfTI-1');
fseek(id,40,'bof'); dims = fread(id,8,'int16=>double')';
n = dims(1); assert(n >= 3 && n <= 7,'Invalid NIfTI dimension count');
shape = dims(2:n+1);
assert(isequal(shape(1:3),[91 109 91]) && all(shape>0),'Unexpected reference grid in %s',path);
fseek(id,70,'bof'); datatype = fread(id,1,'int16=>double');
fseek(id,76,'bof'); pixdim = fread(id,8,'float32=>double')';
fseek(id,108,'bof'); scale = fread(id,3,'float32=>double');
offset = scale(1); slope = scale(2); intercept = scale(3);
assert(isfinite(offset) && offset==floor(offset) && offset>=352 && offset<2^24,'Invalid NIfTI data offset');
fseek(id,252,'bof'); forms = fread(id,2,'int16=>double');
if forms(2) > 0
    fseek(id,280,'bof'); affine = [reshape(fread(id,12,'float32=>double'),4,3)'; 0 0 0 1];
else
    assert(forms(1)>0,'Missing NIfTI spatial transform');
    fseek(id,256,'bof'); q = fread(id,6,'float32=>double');
    b=q(1); c=q(2); d=q(3); a2=1-b*b-c*c-d*d;
    if a2 < 1e-7
        mag=sqrt(b*b+c*c+d*d); b=b/mag; c=c/mag; d=d/mag; w=0;
    else
        w=sqrt(a2);
    end
    rot=[w*w+b*b-c*c-d*d, 2*(b*c-w*d), 2*(b*d+w*c); ...
         2*(b*c+w*d), w*w+c*c-b*b-d*d, 2*(c*d-w*b); ...
         2*(b*d-w*c), 2*(c*d+w*b), w*w+d*d-b*b-c*c];
    step=pixdim(2:4); if pixdim(1)<0, step(3)=-step(3); end
    affine=[rot*diag(step),q(4:6);0 0 0 1];
end
expected=[-2 0 0 90;0 2 0 -126;0 0 2 -72;0 0 0 1];
assert(all(abs(affine(:)-expected(:))<=1e-4),'Unexpected MNI affine: %s',path);
fseek(id,0,'bof'); header=fread(id,offset,'uint8=>uint8'); assert(numel(header)==offset,'Truncated NIfTI header');
reference=struct('header',header,'byteOrder',order,'shape',shape,'affine',affine);
a=[]; if headerOnly, return; end
assert(numel(shape)==3,'Expected a 3-D scalar map: %s',path);
ids=[2 4 8 16 64 256 512 768 1024 1280];
types={'uint8','int16','int32','single','double','int8','uint16','uint32','int64','uint64'};
k=find(ids==datatype,1); assert(~isempty(k),'Unsupported NIfTI scalar type %g',datatype);
v=fread(id,prod(shape),[types{k} '=>double']);
assert(numel(v)==prod(shape),'Truncated NIfTI image: %s',path);
if slope~=0 && isfinite(slope)
    assert(isfinite(intercept),'Invalid NIfTI offset');
    v=v*slope+intercept;
end
a=reshape(single(v),shape);
assert(all(isfinite(a(:))),'Nonfinite map values: %s',path);
end
