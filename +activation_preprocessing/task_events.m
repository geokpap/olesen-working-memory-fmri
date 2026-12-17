function varargout = task_events(action,varargin)
% Six manuscript task EVs from Presentation's 0.1-ms clock.
switch char(action)
    case 'main_events'
        [varargout{1:nargout}]=parse(varargin{1});
    case 'build_events'
        [vol,names]=build(varargin{1}); varargout={vol,names}; varargout=varargout(1:nargout);
    case 'write_events'
        logfile=varargin{1}; folder=char(varargin{2});
        [vol,names]=build(fileread(logfile,'Encoding','UTF-8'));
        assert(~isfolder(folder) && ~isfile(folder),'Choose a new event directory.');
        mkdir(folder); paths=cell(1,6);
        for k=1:6
            paths{k}=fullfile(folder,names{k});
            text=sprintf('%.10g\t%.10g\t1\n', (vol{k}/10000).');
            olesen.writeText(text,paths{k});
        end
        varargout={paths};
    otherwise
        error('Unknown task-event operation %s',action);
end
end
function [events,scenario]=parse(raw)
if isa(raw,'uint8'), raw=native2unicode(raw(:).','UTF-8'); end
raw=char(raw); lines=regexp(raw,'\r\n|\r|\n','split');
events=struct('kind',{},'code',{},'ticks',{}); scenario='';
for j=1:numel(lines)
    line=lines{j};
    if ~isempty(line) && double(line(1))==65279, line=line(2:end); end
    if isempty(scenario)
        match=regexp(line,'^Scenario\s*-\s*(.+)','tokens','once');
        if ~isempty(match), scenario=strtrim(match{1}); end
    end
    p=regexp(line,'\t','split');
    if numel(p)<5 || ~any(strcmp(p{3},{'Manual','Pulse','Picture','Response'})), continue; end
    if isempty(regexp(strtrim(p{5}),'^[+-]?\d+$','once')), continue; end
    events(end+1)=struct('kind',p{3},'code',p{4},'ticks',str2double(p{5})); %#ok<AGROW>
end
end
function [tables,names]=build(raw)
ev=parse(raw); kinds={ev.kind}; codes={ev.code}; ticks=[ev.ticks];
pulses=ticks(strcmp(kinds,'Pulse')&strcmp(codes,'100'));
labels={'Control-task','WM3-task','WM5-task'};
markers=find(strcmp(kinds,'Manual')&ismember(codes,labels));
assert(~isempty(pulses) && numel(markers)==12,'Need a scanner pulse and 12 trial markers.');
zero=min(pulses); names=cell(1,6); tables=repmat({zeros(0,2)},1,6);
loads={'control','wm3','wm5'}; phases={'learn','recall'};
for i=1:3
    for j=1:2, names{2*i-2+j}=sprintf('ev_%s_%s.txt',loads{i},phases{j}); end
end
blanks=ticks(strcmp(kinds,'Picture') & ~cellfun('isempty',regexpi(codes,'blank','once')));
for m=markers
    first=ticks(m); label=find(strcmp(labels,codes{m})); next=blanks(blanks>first);
    assert(~isempty(next),'Missing the next Blank marker.');
    stop=min(next); boundary=stop-120000; assert(first<boundary,'Invalid task-defined phase duration.');
    tables{2*label-1}(end+1,:)=[first-zero boundary-first];
    tables{2*label}(end+1,:)=[boundary-zero stop-boundary];
end
end
