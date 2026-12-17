function [result,bytes] = verified_io(action,path,within)
% Pin file identity using POSIX NIO attributes before and after a streaming hash.
if nargin>=3
    p=activation_preprocessing.support('canon',path); root=activation_preprocessing.support('canon',within);
    assert(startsWith(p,[root filesep]),'File leaves private session');
end
if strcmp(action,'stamp'), result=stamp(path); bytes=result.bytes; return; end
assert(strcmp(action,'stable_sha256'),'Unknown file verification operation');
first=[]; delays=[5 15 30];
for attempt=1:4
    try
        before=stamp(path);
        if isempty(first), first=before; end
        assert(isequal(first,before),'Source changed between attempts');
        result=olesen.sha256(path); after=stamp(path);
        assert(isequal(first,after),'Source changed during SHA-256');
        bytes=first.bytes; return
    catch ex
        transient=~isempty(regexpi(ex.message,'stale|timed out|bad file descriptor|connection (reset|aborted)|network (unreachable|is down)|input/output error|transport endpoint','once'));
        if attempt==4 || ~transient, rethrow(ex); end
        pause(delays(attempt));
    end
end
end
function s=stamp(path)
f=javaObject('java.io.File',char(path)); assert(f.isFile(),'Missing regular file: %s',path);
p=f.toPath(); opts=javaArray('java.nio.file.LinkOption',0);
m=javaMethod('readAttributes','java.nio.file.Files',p,'unix:size,lastModifiedTime,ctime,dev,ino',opts);
s=struct('bytes',double(m.get('size')),'mtime',char(m.get('lastModifiedTime').toString()),...
    'ctime',char(m.get('ctime').toString()),'dev',num2str(m.get('dev')),'ino',num2str(m.get('ino')));
end
