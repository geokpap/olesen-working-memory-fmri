function varargout=nifti(action,varargin)
% Single-file scalar NIfTI-1. Zero-based RAS affine; preserve raw header and scaling.
switch action
    case {'info','read'}
        filename=varargin{1};
        if strcmp(action,'info') && endsWith(filename,'.gz')
            raw=javaObject('java.io.FileInputStream',char(filename)); gz=javaObject('java.util.zip.GZIPInputStream',raw);
            c=onCleanup(@()gz.close()); bytes=zeros(348,1,'uint8');
            for i=1:348
                v=gz.read(); assert(v>=0,'Truncated compressed NIfTI header'); bytes(i)=uint8(v);
            end
            h=parse(bytes); varargout{1}=h; return
        end
        [local,cleanup]=unzipfile(filename); %#ok<ASGLU>
        f=fopen(local,'rb'); assert(f>=0,'Cannot read NIfTI'); c=onCleanup(@()fclose(f));
        h=parse(fread(f,348,'*uint8')); varargout{1}=h;
        if strcmp(action,'read')
            assert(fseek(f,h.offset,'bof')==0,'Bad NIfTI offset');
            [raw,n]=fread(f,prod(h.shape),['*' h.type],0,h.endian); assert(n==prod(h.shape),'Truncated NIfTI');
            raw=reshape(raw,h.shape); val=double(raw)*h.slope+h.inter;
            varargout{2}=val;
        end
    case 'write'
        filename=varargin{1}; a=varargin{2}; h=varargin{3}; hdr=h.bytes; sh=size(a);
        types={'uint8','int16','int32','single','double','int8','uint16','uint32','int64','uint64'};
        codes=[2 4 8 16 64 256 512 768 1024 1280]; bits=[8 16 32 32 64 8 16 32 64 64]; i=find(strcmp(types,class(a)),1); assert(~isempty(i),'Unsupported output type');
        hdr=put(hdr,40,[numel(sh) sh ones(1,7-numel(sh))],'int16',h.swap);
        hdr=put(hdr,70,codes(i),'int16',h.swap); hdr=put(hdr,72,bits(i),'int16',h.swap);
        hdr=put(hdr,108,[352 1 0],'single',h.swap);
        [plain,finish,cleanup]=outputpath(filename); %#ok<ASGLU>
        f=fopen(plain,'wb',h.endian); assert(f>=0); c=onCleanup(@()fclose(f));
        fwrite(f,hdr,'uint8'); fwrite(f,zeros(1,4),'uint8'); assert(fwrite(f,a,class(a))==numel(a)); clear c; finish();
    case 'patch_tr'
        filename=varargin{1}; tr=varargin{2}; corrected=varargin{3}; target=varargin{4};
        [local,cleanup]=unzipfile(filename); %#ok<ASGLU>
        [plain,finish,cleanout]=outputpath(target); %#ok<ASGLU>
        copyfile(local,plain,'f'); h=activation_preprocessing.nifti('info',local);
        f=fopen(plain,'r+',h.endian); assert(f>=0); c=onCleanup(@()fclose(f));
        fseek(f,92,'bof'); fwrite(f,tr,'single'); fseek(f,123,'bof'); fwrite(f,bitor(bitand(h.bytes(124),uint8(7)),uint8(8)),'uint8');
        if corrected
            fseek(f,74,'bof'); fwrite(f,0,'int16'); fseek(f,120,'bof'); fwrite(f,0,'int16'); fwrite(f,0,'uint8');
            fseek(f,132,'bof'); fwrite(f,0,'single');
        end
        clear c; finish();
    case 'template'
        bytes=zeros(348,1,'uint8'); [~,~,e]=computer; sw=e=='B';
        bytes=put(bytes,0,348,'int32',sw); bytes=put(bytes,40,[4 3 3 32 100 1 1 1],'int16',sw);
        bytes=put(bytes,70,[16 32],'int16',sw); bytes=put(bytes,76,[1 2 2 2 2 1 1 1],'single',sw);
        bytes=put(bytes,108,352,'single',sw); bytes(124)=10;
        bytes=put(bytes,254,1,'int16',sw);
        rows=[2 0 0 0;0 2 0 0;0 0 2 0]; bytes=put(bytes,280,reshape(rows.',[],1),'single',sw);
        bytes(345:348)=uint8([110 43 49 0]); varargout{1}=parse(bytes);
    otherwise, error('Unknown NIfTI operation');
end
end
function h=parse(b)
b=uint8(b(:)); assert(numel(b)==348,'Incomplete NIfTI header');
s=typecast(b(1:4),'int32'); sw=s~=348; assert(s==348 || swapbytes(s)==348,'Single-file NIfTI-1 required');
[~,~,e]=computer; little=xor(e=='L',sw); if little, endian='ieee-le'; else, endian='ieee-be'; end
g=@(off,n,typ)getb(b,off,n,typ,sw);
assert(isequal(b(345:348).',uint8([110 43 49 0])),'NIfTI single-file magic required');
dims=g(40,8,'int16'); assert(dims(1)>=3 && dims(1)<=7); sh=dims(2:dims(1)+1); assert(all(sh>0));
pix=g(76,8,'single'); sform=g(254,1,'int16'); qform=g(252,1,'int16');
if sform>0
    A=[reshape(g(280,12,'single'),4,3).';0 0 0 1];
elseif qform>0
    q=g(256,3,'single'); aa=1-sum(q.^2);
    if aa<3*eps('single'), q=q/norm(q); a=0; else, a=sqrt(aa); end
    x=q(1); y=q(2); z=q(3);
    R=[a*a+x*x-y*y-z*z 2*(x*y-a*z) 2*(x*z+a*y);2*(x*y+a*z) a*a+y*y-x*x-z*z 2*(y*z-a*x);2*(x*z-a*y) 2*(y*z+a*x) a*a+z*z-x*x-y*y];
    sp=pix(2:4); if pix(1)<0, sp(3)=-sp(3); end
    A=[R*diag(sp) g(268,3,'single').';0 0 0 1];
else
    sp=pix(2:4).*[-1 1 1]; A=[diag(sp) (-sp.*(sh(1:3)-1)/2).';0 0 0 1];
end
sc=g(112,2,'single'); if sc(1)==0 || ~isfinite(sc(1)), sc=[1 0]; end
types={'uint8','int16','int32','single','double','int8','uint16','uint32','int64','uint64'}; codes=[2 4 8 16 64 256 512 768 1024 1280];
i=find(codes==g(70,1,'int16'),1); assert(~isempty(i),'Unsupported NIfTI scalar datatype');
h=struct('bytes',b,'swap',sw,'endian',endian,'shape',sh,'pixdim',pix(2:end),'affine',A,'type',types{i},...
    'slope',sc(1),'inter',sc(2),'offset',g(108,1,'single'),'timeUnit',double(bitand(b(124),uint8(56))));
assert(h.offset>=352 && h.offset==fix(h.offset) && all(isfinite(A(:))),'Invalid NIfTI image offset or affine');
end
function v=getb(b,off,n,type,sw)
len=numel(typecast(cast(0,type),'uint8')); v=typecast(b(off+(1:len*n)),type); if sw, v=swapbytes(v); end
v=double(v(:).');
end
function b=put(b,off,values,type,sw)
v=cast(values(:),type); if sw, v=swapbytes(v); end
v=typecast(v,'uint8'); b(off+(1:numel(v)))=v;
end
function [p,cleanup]=unzipfile(p)
cleanup=[];
if endsWith(p,'.gz')
    t=tempname; mkdir(t); cleanup=onCleanup(@()rmdir(t,'s')); files=gunzip(p,t); p=files{1};
end
end
function [plain,finish,c]=outputpath(name)
t=tempname(fileparts(name)); mkdir(t); c=onCleanup(@()rmdir(t,'s')); plain=fullfile(t,'image.nii');
finish=@()commit(plain,name);
end
function commit(plain,name)
if endsWith(name,'.gz'), z=gzip(plain); movefile(z{1},name,'f'); else, movefile(plain,name,'f'); end
end
