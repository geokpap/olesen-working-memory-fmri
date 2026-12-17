function varargout = ppi_nifti(mode, path, varargin)
% NIfTI-1 serializer. Use the original zero-based sform and apply slope/intercept explicitly.
switch mode
    case {'read','header'}
        [fid,discard,endi] = stream(path); %#ok<ASGLU>
        readAt = @(pos,n,kind) slice(fid,pos,n,kind);
        d = double(readAt(40,8,'int16'))'; ndim = d(1);
        assert(ndim>=3 && ndim<=7, 'Invalid NIfTI dimensionality.');
        dims=d(2:ndim+1);
        while numel(dims)>3 && dims(end)==1, dims(end)=[]; end
        h=struct('dims',dims,'type',double(readAt(70,1,'int16')), ...
            'pixdim',double(readAt(76,8,'float32')).','offset',double(readAt(108,1,'float32')), ...
            'slope',double(readAt(112,1,'float32')),'inter',double(readAt(116,1,'float32')), ...
            'units',double(readAt(123,1,'uint8')),'sform',double(readAt(254,1,'int16')), ...
            'affine',[reshape(double(readAt(280,12,'float32')),4,3).';0 0 0 1], ...
            'endian',endi);
        assert(h.offset>=352 && fix(h.offset)==h.offset && h.sform>0, 'Expected a single-file NIfTI with an sform.');
        h.bytes=readAt(0,h.offset,'*uint8');
        if strcmp(mode,'header'), varargout={h}; return; end
        switch h.type
            case 2, kind='uint8'; case 4, kind='int16'; case 8, kind='int32';
            case 16, kind='single'; case 64, kind='double'; case 256, kind='int8';
            case 512, kind='uint16'; case 768, kind='uint32'; otherwise, error('Unsupported NIfTI datatype %d',h.type);
        end
        arr=readAt(h.offset,prod(dims),['*' kind]); assert(numel(arr)==prod(dims),'Short NIfTI image.');
        arr=reshape(single(arr),dims);
        if isfinite(h.slope) && h.slope~=0
            if h.slope~=1, arr=arr.*single(h.slope); end
            if isfinite(h.inter) && h.inter~=0, arr=arr+single(h.inter); end
        end
        assert(all(isfinite(arr(:))),'Nonfinite native NIfTI data.');
        varargout={arr,h};
    case 'write'
        a=varargin{1}; h=varargin{2};
        assert(endsWith(path,'.nii.gz'),'Use .nii.gz outputs.');
        path=char(path); tmp=tempname(fileparts(path)); plain=[tmp '.nii'];
        clean=onCleanup(@()tidy({plain,[plain '.gz']})); %#ok<NASGU>
        [fid,msg]=fopen(plain,'w',h.endian); assert(fid>0,msg);
        closefile=onCleanup(@()fclose(fid));
        fwrite(fid,h.bytes,'uint8');
        dims=size(a); if numel(dims)<3, dims(3)=1;end
        switch class(a)
            case 'uint8', datatype=2; bits=8;
            case 'single',datatype=16; bits=32;
            case 'int32',datatype=8;bits=32;
            otherwise,error('Unsupported output class %s.',class(a));
        end
        fseek(fid,40,'bof');fwrite(fid,[numel(dims),dims,ones(1,7-numel(dims))],'int16');
        fseek(fid,70,'bof');fwrite(fid,[datatype,bits],'int16');
        fseek(fid,112,'bof');fwrite(fid,[1,0],'float32');
        fseek(fid,h.offset,'bof');fwrite(fid,a,class(a));clear closefile;
        gzip(plain); [ok,msg]=movefile([plain '.gz'],path,'f'); assert(ok,msg);
    otherwise,error('Unknown NIfTI operation.');
end
end

function bytes=slice(fid,pos,n,typ)
assert(fseek(fid,pos,'bof')==0,'Invalid NIfTI offset.');
bytes=fread(fid,n,typ);
end

function [fid,done,endi]=stream(path)
path=char(path); folder='';
if endsWith(path,'.gz')
    folder=tempname; mkdir(folder);
    try
        gzFiles=gunzip(path,folder); path=gzFiles{1};
    catch err
        rmdir(folder,'s'); rethrow(err);
    end
end
fid=fopen(path,'r','ieee-le'); assert(fid>0,'Cannot open NIfTI.');
endi='ieee-le'; tag=fread(fid,1,'int32');
if tag~=348, fclose(fid); endi='ieee-be';fid=fopen(path,'r',endi);tag=fread(fid,1,'int32'); end
done=onCleanup(@()finish(fid,folder)); assert(tag==348,'Expected NIfTI-1 input.');
end

function finish(fid,folder)
fclose(fid);if ~isempty(folder)&&isfolder(folder),rmdir(folder,'s');end
end

function tidy(files)
for i=1:numel(files),if isfile(files{i}),delete(files{i});end,end
end
