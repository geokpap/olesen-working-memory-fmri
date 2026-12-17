function finishStage(work, output, key, names)
items=repmat(struct('name','','sha256',''),numel(names),1);
for i=1:numel(names)
    items(i).name=char(names{i}); path=fullfile(work,items(i).name);
    assert(isfile(path),'Missing expected output: %s',path); items(i).sha256=char(olesen.sha256(path));
end
olesen.writeJson(struct('key',key,'files',items),fullfile(work,'MATLAB_ENGINE_COMPLETE.json'));
assert(~isfolder(output),'Output appeared during processing');
[ok,msg]=movefile(work,output); assert(ok,'%s',msg);
end
