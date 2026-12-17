function mniWrite(path, a, ref)
% Retain the spatial transform/header extensions while writing an unscaled 3-D map.
assert(isequal(size(a),[91 109 91]),'Expected a 3-D MNI map');
types={'uint8','int32','single'}; ids=[2,8,16]; bits=[8,32,32];
k=find(strcmp(types,class(a)),1); assert(~isempty(k),'Unsupported output class');
work=tempname; mkdir(work); clean=onCleanup(@() rmdir(work,'s')); %#ok<NASGU>
plain=fullfile(work,'image.nii');
id=fopen(plain,'w',ref.byteOrder); assert(id>=0,'Cannot create NIfTI');
closing=onCleanup(@() fclose(id));
fwrite(id,ref.header,'uint8'); fseek(id,40,'bof');
fwrite(id,[3,size(a),1,1,1,1],'int16'); fseek(id,70,'bof');
fwrite(id,[ids(k),bits(k)],'int16'); fseek(id,112,'bof'); fwrite(id,[1 0],'float32');
fseek(id,numel(ref.header),'bof'); count=fwrite(id,a,class(a));
assert(count==numel(a),'Incomplete NIfTI write'); clear closing
files=gzip(plain,work); [ok,msg]=movefile(files{1},path,'f'); assert(ok,'%s',msg);
end
