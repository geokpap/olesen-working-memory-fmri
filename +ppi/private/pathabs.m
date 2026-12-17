function path=pathabs(path,base)
if nargin<2,base=pwd;end
f=java.io.File(char(path));if ~f.isAbsolute(),f=java.io.File(char(base),char(path));end
path=char(f.getCanonicalPath());
end
