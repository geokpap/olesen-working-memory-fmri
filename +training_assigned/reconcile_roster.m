function audit = reconcile_roster(clinicalFile,pairsFile,inventoryFile,membershipFile, ...
    registryFile,datedWorkbook,allocationWorkbook,privateOutput,crosswalkFile)
% Reconcile assignment for the intervention-window paired imaging participants.
% Seven controlled sources are required, in this order: clinical TSV, MB pair
% TSV, PARTICIPANTS.csv, SOURCE_LINKED_MEMBERSHIP.csv, audit_training_registry.csv,
% SJMB12 allocation workbook with end dates, and the original allocation workbook.
% Both workbook arguments use sheet 1. Lossless first-sheet CSV exports with
% ISO dates and original column labels are also supported for an independent replay.
% The optional eighth argument writes a PRIVATE, subject-level TSV. Leave it
% empty to return aggregate audit counts only. Choose a new restricted path.
% The optional ninth argument is a private TSV mapping 'subject' to 'mrn' for
% each SJMB12 subject. Without it, the clinical subject field must itself be
% the authorized original numeric linkage identifier (never a numeric pseudonym).
% COGTRN assignment uses the paired imaging arm specified by the parent study.
% This rule applies only to its verified longitudinal imaging cohort.
if nargin < 8, privateOutput = ''; end
if nargin < 9, crosswalkFile = ''; end
clinical = select(textFile(clinicalFile,char(9)),{'window','subject','group','protocol','training_assignment'});
clinical = clinical(strcmp(clinical(:,1),'MB34'),:);
assert(~isempty(clinical),'Missing primary clinical roster.');
subject = clinical(:,2); group = clinical(:,3); protocol = clinical(:,4);
uniqueKeys(subject);
mb = strcmp(group,'MB'); sj = strcmp(protocol,'SJMB12'); cog = strcmp(protocol,'COGTRN');
assert(all(mb | strcmp(group,'ALL')) && all(sj | cog) && all(~sj | mb),'Unexpected diagnosis/protocol.');
pairs = select(textFile(pairsFile,char(9)),{'interval','subject','earlier_session','later_session'});
pairs = pairs(strcmp(pairs(:,1),'TP3-TP4'),:);
members = select(textFile(membershipFile,','),{'subject','protocol_in_behavior_source','date1','date2', ...
    'cognitive_assignment','compliance_original','consent_date','completion_date'});
inventory = select(textFile(inventoryFile,','),{'subject','group','date1','date2','cohort','include_full'});
inventory = inventory(ismember(lower(inventory(:,6)),{'1','true','yes'}) & ...
    ismember(inventory(:,5),{'ALL_days1and2','MB_days3and4'}),:);
inventory = matched(inventory,1,subject,true);
assert(all(strcmp(group,inventory(:,2))) && all(strcmp(inventory(mb,5),'MB_days3and4')) && ...
    all(strcmp(inventory(~mb,5),'ALL_days1and2')),'Incorrect primary imaging cohort.');
members = matched(members,1,subject(mb),true);
pairs = matched(pairs,2,subject(mb),true);
registry = select(textFile(registryFile,','),{'subject','protocol','assigned_arm','study_enrollment_report'});
registry = matched(registry,1,subject(mb),false);
assert(all(strcmp(members(:,2),protocol(mb))),'Source-linked protocol differs.');
first = cellfun(@iso,inventory(:,3),'UniformOutput',false);
last = cellfun(@iso,inventory(:,4),'UniformOutput',false);
assert(all(~cellfun(@isempty,first)) && all(~cellfun(@isempty,last)) && ...
    all(datenum(first,'yyyy-mm-dd')<datenum(last,'yyyy-mm-dd')),'Invalid assessment interval.');
checkDates(members(:,3),first(mb)); checkDates(members(:,4),last(mb));
checkDates(pairs(:,3),first(mb)); checkDates(pairs(:,4),last(mb));

% Translate authorized keys only for the SJMB12 allocation comparison.
if isempty(crosswalkFile)
    rawKeys = subject(sj);
else
    cross = select(textFile(crosswalkFile,char(9)),{'subject','mrn'});
    cross = matched(cross,1,subject(sj),false); rawKeys = cross(:,2);
end
keys = cellfun(@numericKey,rawKeys,'UniformOutput',false); uniqueKeys(keys);
cols = {'MRN#','Int PID','Randomization','Complier','Cog Int Consent'};
dated = sheet(datedWorkbook,[cols,{'Cogmed End Date'}]);
priorSheet = sheet(allocationWorkbook,cols);
[iD,hasD] = allocationRows(dated,keys); [iP,hasP] = allocationRows(priorSheet,keys);
assert(isequal(hasD,hasP),'Allocation workbooks disagree on presence.');
n = numel(subject); sjIdx = find(sj); mbIdx = find(mb);
assignment = repmat({'training'},n,1); % Only the validated COGTRN rows use this default.
changed = false(n,1); endDate = repmat({''},n,1); consent = endDate; adherence = endDate;
for k = 1:numel(sjIdx)
    i = sjIdx(k); j = find(mbIdx==i); old = clinical{i,5};
    assert(strncmp(registry{j,2},'SJMB12',6),'Registry protocol mismatch.');
    documentedNonenrollment = strcmpi(registry{j,4},'NOT_ENROLLED_CONFIRMED_BY_TEAM_REPLY_AND_USER_MRN_LINKAGE');
    if ~hasD(k)
        assert(documentedNonenrollment && strcmp(old,'not_enrolled') && ...
            strcmpi(members{j,5},'UNKNOWN') && strcmpi(registry{j,3},'Unknown'), ...
            'Absent allocation requires independent affirmative non-enrollment evidence.');
        assignment{i} = 'not_enrolled';
        continue
    end
    d = dated(iD(k),:); b = priorSheet(iP(k),:);
    assert(isequal(d(2:4),b(2:4)) && strcmp(iso(d{5}),iso(b{5})) && ~documentedNonenrollment, ...
        'Allocation, consent, compliance or enrollment sources disagree.');
    assignment{i} = arm(d{3});
    assert(strcmp(assignment{i},arm(members{j,5})) && strcmp(d{4},members{j,6}),'Source-linked assignment/compliance mismatch.');
    assert(strcmpi(registry{j,3},'Unknown') || strcmp(arm(registry{j,3}),assignment{i}),'Historical arm conflicts.');
    consent{i} = iso(d{5}); endDate{i} = iso(d{6}); adherence{i} = d{4};
    assert(strcmp(consent{i},iso(members{j,7})) && strcmp(endDate{i},iso(members{j,8})), ...
        'Consent or completion differs across sources.');
    if ~isempty(endDate{i})
        day = datenum(endDate{i},'yyyy-mm-dd');
        assert(day>=datenum(first{i},'yyyy-mm-dd') && day<=datenum(last{i},'yyyy-mm-dd'), ...
            'Recorded completion outside the selected interval.');
    end
    changed(i) = ~strcmp(old,assignment{i});
    assert(~changed(i) || (strcmp(old,'unknown') && strcmp(assignment{i},'training')), ...
        'Unexpected change to the clinical registry classification.');
end
include = strcmp(assignment,'training');
audit = struct('primary',n,'assigned_ALL',sum(include & ~mb),'assigned_MB',sum(include & mb), ...
    'assigned_COGTRN_ALL',sum(include & cog & ~mb),'assigned_COGTRN_MB',sum(include & cog & mb), ...
    'assigned_SJMB12_MB',sum(include & sj),'SJMB12_waitlist',sum(sj & strcmp(assignment,'waitlist')), ...
    'SJMB12_not_enrolled',sum(sj & strcmp(assignment,'not_enrolled')), ...
    'SJMB12_assigned_with_completion_in_window',sum(sj & include & ~cellfun(@isempty,endDate)), ...
    'SJMB12_assigned_DNF_without_end_date',sum(sj & include & strcmpi(adherence,'No - DNF') & cellfun(@isempty,endDate)), ...
    'SJMB12_resolved_registry_assignments',sum(changed));
if ~isempty(privateOutput)
    assert(~isfile(privateOutput) && ~isfolder(privateOutput),'Choose a new private roster path.');
    rows = [subject,group,protocol,assignment,cellstr(num2str(include,'%d')),first,last,consent,endDate,adherence];
    header = {'subject','group','protocol','assignment','include','first_visit','later_visit', ...
        'training_consent_date','training_completion_date','compliance_as_recorded'};
    lines = [header; rows];
    for i=1:numel(lines)
        assert(isempty(regexp(lines{i},'[\t\r\n]','once')),'Unsafe private TSV field.');
    end
    out = cell(size(lines,1),1);
    for i=1:numel(out), out{i} = strjoin(lines(i,:),char(9)); end
    olesen.writeText([strjoin(out,char(10)) char(10)],privateOutput);
end
end

function data = matched(data,col,keys,exact)
uniqueKeys(data(:,col)); [ok,idx] = ismember(keys,data(:,col));
assert(all(ok) && (~exact || numel(keys)==size(data,1)),'Roster membership differs between sources.');
data = data(idx,:);
end

function uniqueKeys(keys)
assert(all(~cellfun(@isempty,keys)) && numel(keys)==numel(unique(keys)),'Missing, ambiguous or repeated linkage key.');
end

function [idx,present] = allocationRows(data,keys)
% Preserve unmatched prefixed registry codes. Only strictly numeric original
% identifiers may bind; leading zeros carry no information for this source.
allKeys = repmat({''},size(data,1),1);
for i=1:size(data,1)
    value = data{i,1};
    if ~isempty(regexp(value,'^[0-9]+$','once')), allKeys{i} = numericKey(value); end
end
relevant = find(ismember(allKeys,keys)); uniqueKeys(allKeys(relevant));
[present,idx] = ismember(keys,allKeys);
end

function val = numericKey(val)
assert(~isempty(regexp(val,'^[0-9]+$','once')),'Use an authorized numeric linkage key or provide a crosswalk.');
val = regexprep(val,'^0+',''); assert(~isempty(val),'All-zero linkage key.');
end

function result = arm(value)
switch lower(strtrim(value))
    case 'intervention', result = 'training';
    case {'waitlist','waitlist control'}, result = 'waitlist';
    otherwise, error('Unrecognized matched allocation arm.');
end
end

function checkDates(raw,expected)
actual = cellfun(@iso,raw,'UniformOutput',false);
assert(isequal(actual,expected),'Selected assessment dates differ between sources.');
end

function s = iso(v)
if isempty(v) || any(strcmpi(v,{'NA','N/A','Unknown','None'})), s=''; return; end
formats = {'yyyy-mm-dd','mm/dd/yyyy','yyyymmdd','mm/dd/yy','yyyy-mm-dd HH:MM:SS'};
patterns = {'^\d{4}-\d\d-\d\d$','^\d{1,2}/\d{1,2}/\d{4}$','^\d{8}$', ...
    '^\d{1,2}/\d{1,2}/\d\d$','^\d{4}-\d\d-\d\d \d\d:\d\d:\d\d$'};
for j=1:numel(formats)
    if ~isempty(regexp(v,patterns{j},'once'))
        s = datestr(datenum(v,formats{j}),'yyyy-mm-dd');
        return
    end
end
error('Unrecognized source date. Export calendar dates in ISO format.');
end

function data = select(raw,names)
[ok,cols] = ismember(names,raw(1,:));
assert(all(ok) && all(cellfun(@(s) sum(strcmp(s,raw(1,:)))==1,names)),'Missing or repeated source column.');
data = raw(2:end,cols);
end

function raw = textFile(file,delim)
% Read quoted CSV/TSV fields as text to retain zeros in the source keys.
fid = fopen(file,'rt','n','UTF-8'); assert(fid>=0,'Cannot open controlled source table.');
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
raw = {}; line = fgetl(fid);
while ischar(line)
    line = strrep(line,char(13),'');
    if ~isempty(line)
        % Sentinel preserves trailing empty fields in MATLAB and Octave.
        field = textscan([line delim 'ENDROW'],'%q','Delimiter',delim,'Whitespace','');
        row = field{1}.';
        assert(strcmp(row{end},'ENDROW'),'Malformed quoted source row.');
        row = row(1:end-1);
        if isempty(raw)
            row{1} = regexprep(row{1},'^[\x{FEFF}]',''); raw = row;
        else
            assert(size(raw,2)==numel(row),'Source table row width differs from header.');
            raw(end+1,:) = row; %#ok<AGROW>
        end
    end
    line = fgetl(fid);
end
assert(~isempty(raw),'Empty source table.');
end

function raw = sheet(file,names)
[~,~,ext] = fileparts(file);
if strcmpi(ext,'.csv'), raw = select(textFile(file,','),names); return; end
assert(strcmpi(ext,'.xlsx'),'Use an original XLSX or a lossless first-sheet CSV export.');
% MATLAB interprets Excel date styles and workbook-specific date epochs.
all = readcell(file,'Sheet',1);
% Ignore unrelated study fields, including names, mixed cells or fractional values.
header = all(1,:);
for k=1:numel(header)
    if ischar(header{k}) || isstring(header{k}), header{k} = strtrim(char(header{k}));
    else, header{k} = ''; end
end
all(1,:) = header; raw = select(all,names);
for k=1:numel(raw)
    v = raw{k};
    if isempty(v) || (isscalar(v) && ismissing(v))
        raw{k} = '';
    elseif isdatetime(v)
        raw{k} = datestr(v,'yyyy-mm-dd');
    elseif isnumeric(v)
        assert(isfinite(v) && v==fix(v),'Unexpected noninteger field in allocation workbook.');
        raw{k} = sprintf('%.0f',v);
    else
        raw{k} = strtrim(char(v));
    end
end
end
