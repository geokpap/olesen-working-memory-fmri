function zipMember(archive,member,destination)
% Stream one literal named member into a caller-selected file; never expand archive paths.
archive=javaObject('java.util.zip.ZipFile',char(archive)); closeZip=onCleanup(@() archive.close());
entry=archive.getEntry(char(member)); assert(~isempty(entry)&&~entry.isDirectory(),'Missing archive member %s',member);
src=javaMethod('newChannel','java.nio.channels.Channels',archive.getInputStream(entry)); closeIn=onCleanup(@() src.close());
out=javaObject('java.io.FileOutputStream',char(destination)); closeOut=onCleanup(@() out.close()); channel=out.getChannel();
offset=int64(0); sizeIn=int64(entry.getSize()); assert(sizeIn>=0);
while offset<sizeIn
    count=channel.transferFrom(src,offset,min(int64(8*1024*1024),sizeIn-offset));
    assert(count>0,'Truncated member %s',member); offset=offset+count;
end
channel.force(false);
end
