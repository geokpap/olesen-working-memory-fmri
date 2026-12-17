function writeTsv(t,path)
% Write a header and tab-separated values. Commit only after the table is written.
path=char(path); folder=fileparts(path);
if isempty(folder), folder=pwd; end
if ~isfolder(folder), mkdir(folder); end
tmp=[tempname(folder) '.tsv'];
cleanup=onCleanup(@() removeTemp(tmp));
writetable(t,tmp,'FileType','text','Delimiter','\t','QuoteStrings','minimal','Encoding','UTF-8');
[ok,msg]=movefile(tmp,path,'f'); assert(ok,'%s',msg);
end
function removeTemp(path)
if isfile(path), delete(path); end
end
