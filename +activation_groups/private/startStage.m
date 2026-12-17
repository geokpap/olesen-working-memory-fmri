function [work, guard, done] = startStage(output, key)
output=canonicalPath(output); parent=fileparts(output);
if ~isfolder(parent), mkdir(parent); end
file=java.io.RandomAccessFile([output '.lock'],'rw');
try
    lock=file.getChannel().tryLock();
    assert(~isempty(lock),'A worker already owns this output: %s',output);
catch e
    file.close(); rethrow(e)
end
work=tempname(parent); guard=onCleanup(@() release(lock,file,work)); done=false;
if isfolder(output)
    p=fullfile(output,'MATLAB_ENGINE_COMPLETE.json');
    assert(isfile(p),'Existing output is not a verified stage: %s',output);
    rec=olesen.readJson(p); assert(strcmp(rec.key,key),'Stage inputs or options changed: %s',output);
    for i=1:numel(rec.files)
        item=rec.files(i); target=fullfile(output,item.name);
        assert(isfile(target) && strcmp(olesen.sha256(target),item.sha256),'Damaged output: %s',target);
    end
    done=true; return
end
assert(~isfile(output),'Output is a file'); mkdir(work);
end
function release(lock,file,work)
try, lock.release(); catch, end
try, file.close(); catch, end
if isfolder(work), rmdir(work,'s'); end
end
