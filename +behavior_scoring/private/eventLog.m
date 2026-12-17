function E = eventLog(raw)
% Presentation timestamps are integer 0.1-ms ticks.
rows=regexp(raw,'\r\n|\n|\r','split'); data=cell(numel(rows),3); n=0;
for i=1:numel(rows)
    f=strsplit(rows{i},sprintf('\t'),'CollapseDelimiters',false);
    if numel(f)>=5 && any(strcmp(f{3},{'Manual','Picture','Response'})) && ~isempty(regexp(f{5},'^\d+$','once'))
        n=n+1; data(n,:)={str2double(f{5}),string(f{3}),string(f{4})};
    end
end
E=table(cell2mat(data(1:n,1)),string(data(1:n,2)),string(data(1:n,3)), ...
    'VariableNames',{'tick','kind','code'});
assert(all(diff(E.tick)>=0),'Event clock is not monotonic.');
end
