function save_receipt(folder, names, signature)
% Preserve literal slash/dot-containing relative keys for downstream file checks.
names=string(names(:));sizes=zeros(size(names));hashes=strings(size(names));
pieces=cell(numel(names),1); dig=pieces;
for j=1:numel(names)
    p=fullfile(folder,names(j)); entry=dir(p);
    assert(isscalar(entry)&&~entry.isdir&&entry.bytes>0,'Missing output %s',p);
    sizes(j)=entry.bytes; hashes(j)=string(olesen.sha256(p)); key=jsonencode(char(names(j)));
    pieces{j}=[key ':' sprintf('%.0f',sizes(j))];dig{j}=[key ':' jsonencode(char(hashes(j)))];
end
out=['{"files":{' strjoin(pieces,',') '},"sha256":{' strjoin(dig,',') '},"signature":' jsonencode(signature) '}'];
t=[tempname(folder) '.json'];[fid,msg]=fopen(t,'w');assert(fid>0,msg);cl=onCleanup(@()fclose(fid));fwrite(fid,out,'char');clear cl;movefile(t,fullfile(folder,'DONE.json'),'f');
record=struct('path',cellstr(names),'sha256',cellstr(hashes),'size',num2cell(sizes));
olesen.writeJson(struct('signature',signature,'files',record),fullfile(folder,'.ppi_complete.json'));
end
