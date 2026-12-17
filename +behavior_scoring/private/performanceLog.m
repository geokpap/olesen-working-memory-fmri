function trials = performanceLog(raw, run, expected, allowTail)
% Read ordered complete target, Response and elapsed Time triples.
lines = regexp(raw,'\r\n|\n|\r','split');
pattern = '^\s*Olesen[ \t]+Working[ \t]+Memory[ \t]+Task[ \t]*[123]?[ \t]*$';
title = lines(~cellfun(@(x) isempty(regexpi(x,pattern,'once')),lines));
assert(numel(title)==1,'Expected exactly one Olesen run title.');
id = regexp(strtrim(title{1}),'[123]$','match','once');
if isempty(id), namedRun=1; else, namedRun=str2double(id); end
assert(namedRun==run,'Performance title does not match the selected run.');
trials = struct('condition',{},'target',{},'response',{},'elapsed_ms',{});
active=false; responded=false;
for j=1:numel(lines)
    line=strtrim(lines{j});
    if isempty(line) || ~isempty(regexp(line,'^[-=]+$','once')), continue; end
    colon=find(line==':',1);
    if isempty(colon), key=""; val=''; else, key=lower(strtrim(string(line(1:colon-1)))); val=strtrim(line(colon+1:end)); end
    switch key
        case {"control","wm"}
            assert(~active,'Incomplete nonterminal performance record.');
            target = gridSequence(val,false);
            if key=="control"
                assert(isequal(target,1:5),'Invalid Control target.'); condition="Control";
            else
                assert(ismember(numel(target),[3,5]),'Invalid memory load.'); condition="WM"+string(numel(target));
            end
            active=true; responded=false;
        case "response"
            assert(active && ~responded,'Misplaced or duplicate Response.');
            response=gridSequence(val,true); responded=true;
        case "time"
            assert(active && responded && ~isempty(regexp(val,'^\d+$','once')),'Invalid Time or missing Response.');
            trials(end+1)=struct('condition',condition,'target',target,'response',response,'elapsed_ms',str2double(val)); %#ok<AGROW>
            active=false;
        otherwise
            assert(~active && isempty(trials),'Unrecognized line following the start of trials.');
    end
end
assert(~active || (allowTail && ~responded),'Unadjudicated incomplete final trial.');
assert(~isempty(trials),'No complete trials.');
labels=string({trials.condition});
counts=[sum(labels=="Control"),sum(labels=="WM3"),sum(labels=="WM5")];
assert(isequal(counts,expected),'Observed condition counts differ from manifest.');
end

function seq=gridSequence(text,allowEmpty)
if isempty(text)
    assert(allowEmpty,'Missing target.'); seq=zeros(1,0); return;
end
assert(~isempty(regexp(text,'^\d+(\s+\d+)*$','once')),'Invalid grid sequence.');
seq=sscanf(text,'%d').';
assert(all(seq>=1 & seq<=16),'Grid positions lie outside 1 to 16.');
end
