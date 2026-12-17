function archive_member(source,member,base)
% Stream one fixed member; ZIP member paths are never enumerated as destinations.
assert(~startsWith(member,'/') && ~contains(member,'..') && ~contains(member,'\'));
z=java.util.zip.ZipFile(char(source));cl=onCleanup(@()z.close()); %#ok<NASGU>
e=z.getEntry(char(member));assert(~isempty(e)&&~e.isDirectory(),'Missing named archive entry %s.',member);
dest=fullfile(base,member);folder=fileparts(dest);if ~isfolder(folder),mkdir(folder);end
input=z.getInputStream(e); ci=onCleanup(@()input.close()); %#ok<NASGU>
java.nio.file.Files.copy(input,java.io.File(dest).toPath(),javaArray('java.nio.file.CopyOption',0));
end
