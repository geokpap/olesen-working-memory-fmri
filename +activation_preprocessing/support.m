function varargout = support(action,varargin)
% Shared study-stage file and numerical utilities. All paths are local to the private fit.
switch action
    case 'canon', varargout{1}=char(javaObject('java.io.File',char(varargin{1})).getCanonicalPath());
    case 'mkdir'
        f=javaObject('java.io.File',char(varargin{1})); parent=f.getParentFile();
        if ~isempty(parent) && ~parent.isDirectory(), parent.mkdirs(); end
        assert(f.mkdir(),'Output directory already exists or is unavailable: %s',char(varargin{1}));
    case 'write'
        fid=fopen(varargin{1},'wb'); assert(fid>=0,'Cannot write %s',varargin{1});
        c=onCleanup(@()fclose(fid)); b=unicode2native(char(varargin{2}),'UTF-8');
        assert(fwrite(fid,b,'uint8')==numel(b),'Incomplete text write');
    case 'matrix'
        fid=fopen(varargin{1},'wt'); assert(fid>=0,'Cannot write numeric table');
        c=onCleanup(@()fclose(fid)); a=varargin{2}; fmt=varargin{3};
        line=[repmat([fmt ' '],1,size(a,2)-1) fmt '\n']; fprintf(fid,line,a.');
    case 'numeric'
        lines=regexp(strtrim(fileread(varargin{1})),'\r?\n','split'); cells=cell(size(lines));
        for n=1:numel(lines)
            if isempty(strtrim(lines{n})), continue; end
            cells{n}=str2double(regexp(strtrim(lines{n}),'\s+','split'));
        end
        cells=cells(~cellfun('isempty',cells)); assert(~isempty(cells),'Empty table');
        mat=vertcat(cells{:}); assert(all(isfinite(mat(:))),'Nonfinite or invalid numeric table');
        varargout{1}=mat;
    case 'close'
        a=double(varargin{1}); b=double(varargin{2});
        varargout{1}=isequal(size(a),size(b)) && all(abs(a(:)-b(:))<=varargin{3}+varargin{4}*abs(b(:)));
    case 'field'
        obj=varargin{1}; key=varargin{2}; varargout{1}=varargin{3};
        if isfield(obj,key) && ~isempty(obj.(key)), varargout{1}=obj.(key); end
    case 'seq'
        obj=varargin{1};
        if iscell(obj), out=obj; elseif isstruct(obj), out=num2cell(obj); else, out=cellstr(string(obj)); end
        varargout{1}=reshape(out,1,[]);
    case 'binary'
        exe=varargin{1}; root=getenv('FSLDIR');
        options={fullfile(root,'bin',exe),fullfile(root,'share','fsl','bin',exe)};
        for j=1:numel(options)
            if isfile(options{j}), varargout{1}=options{j}; return; end
        end
        error('Missing FSL executable under FSLDIR: %s',exe);
    case 'command'
        args=varargin{1}; folder=varargin{2}; log=varargin{3};
        args=cellfun(@(x)char(string(x)),args,'UniformOutput',false);
        try
            text=olesen.runCommand(args,folder);
        catch ex
            append(log,args,ex.message); rethrow(ex);
        end
        append(log,args,char(text));
    otherwise, error('Unknown support action %s',action);
end
end
function append(path,args,msg)
f=fopen(path,'at'); assert(f>=0,'Cannot open command log'); c=onCleanup(@()fclose(f));
fprintf(f,'%s\n%s\n',jsonencode(args),msg);
end
