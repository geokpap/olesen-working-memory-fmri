function windows = trialEvents(trials, E)
labels=["Control-task","WM3-task","WM5-task"];
starts=find(E.kind=="Manual" & ismember(E.code,labels));
assert(isequal(strrep(E.code(starts),"-task",""),reshape(string({trials.condition}),[],1)), ...
    'Performance trials and event markers differ in count or order.');
stops=[starts(2:end);height(E)+1];
windows=repmat(struct('mark',NaN,'blank',NaN,'ticks',[],'codes',[]),numel(starts),1);
for i=1:numel(starts)
    mark=E.tick(starts(i)); block=E(starts(i)+1:stops(i)-1,:);
    j=find(block.kind=="Picture" & lower(block.code)=="blank" & block.tick>mark,1);
    windows(i).mark=mark;
    if isempty(j), continue; end
    blank=block.tick(j);
    selected=block.kind=="Response" & ismember(block.code,["1","2","3","4","5"]) & block.tick>=mark & block.tick<blank;
    windows(i).blank=blank; windows(i).ticks=block.tick(selected); windows(i).codes=str2double(block.code(selected));
end
end
