function results = compare_waitlist(countsFile,rosterFile,outputFile)
% Compare paired exact WM5 recall change by original SJMB12 study assignment.
% In the manuscript repository:
%   results = training_assigned.compare_waitlist('transitions',transitionFile);
%   results = training_assigned.compare_waitlist(countsFile,rosterFile);
% Supply an optional third argument to export the aggregate results as a TSV.
% The controlled-data route accepts the complete primary behavioral count file
% and the adjudicated roster produced by training_assigned.reconcile_roster.
% Assignment is independent of the child's training attendance or WM5 outcome.
if nargin == 0
    error('Supply the authorized counts and roster, or transitions mode and authorized table.');
end
assert(nargin ~= 1,'Supply both the input mode or counts file and the corresponding table.');
if strcmp(countsFile,'transitions')
    t = readFields(rosterFile,{'arm','before_correct','after_correct','people'});
    arms = t(:,1);
    before = str2double(t(:,2));
    after = str2double(t(:,3));
    people = str2double(t(:,4));
    assert(all(ismember(arms,{'training','waitlist'})) && ...
        all(isfinite(people) & people==fix(people) & people>0),'Invalid assignment or frequency.');
    keys = [strcmp(arms,'training'),before,after];
    assert(size(unique(keys,'rows'),1)==numel(people),'Duplicate assignment and paired score.');
else
    [arms,before,after] = fromRoster(countsFile,rosterFile);
    people = ones(size(before));
end
assert(all(ismember(before,0:6) & ismember(after,0:6)),'WM5 scores must be integers from zero to six.');
[training,trainingSums,trainingMass] = armSummary('training',arms,before,after,people);
[waitlist,waitlistSums,waitlistMass] = armSummary('waitlist',arms,before,after,people);
% Both group sums are integers. This common grid collects all paired sums
% that give the same training-minus-waitlist difference in mean change.
numerator = waitlist.n*trainingSums(:) - training.n*waitlistSums(:).';
weights = trainingMass(:)*waitlistMass(:).';
origin = min(numerator(:));
mass = accumarray(numerator(:)-origin+1,weights(:));
grid = (origin + (0:numel(mass)-1)) * (100/(6*training.n*waitlist.n));
interval = percentiles(grid,mass);
difference = emptyRow('training_minus_waitlist');
difference.change_pp = training.change_pp-waitlist.change_pp;
difference.ci_low_pp = interval(1);
difference.ci_high_pp = interval(2);
results = [training;waitlist;difference];
if nargin == 3 && ~isempty(outputFile)
    exportResults(results,outputFile,{countsFile,rosterFile});
end
end

function [arms,before,after] = fromRoster(countsFile,rosterFile)
roster = readFields(rosterFile,{'subject','group','protocol','assignment'});
ids = roster(:,1);
assert(all(~cellfun(@isempty,ids)) && numel(unique(ids))==numel(ids),'Expected distinct nonempty roster keys.');
assert(all(ismember(roster(:,2),{'MB','ALL'})) && all(ismember(roster(:,3),{'SJMB12','COGTRN'})), ...
    'Unexpected diagnosis or protocol.');
sj = strcmp(roster(:,3),'SJMB12');
assert(all(strcmp(roster(sj,2),'MB')) && ...
    all(ismember(roster(sj,4),{'training','waitlist','not_enrolled'})), ...
    'The SJMB12 cohort requires an adjudicated assignment or verified non-enrollment.');
counts = readFields(countsFile,{'window','subject','group','visit','condition','correct','n'});
primary = counts(strcmp(counts(:,1),'MB34') & strcmp(counts(:,5),'WM5'),:);
[found,participant] = ismember(primary(:,2),ids);
assert(all(found) && all(strcmp(primary(:,3),roster(participant,2))), ...
    'Primary WM5 membership or diagnosis differs from the assignment roster.');
visit = str2double(primary(:,4));
correct = str2double(primary(:,6));
assert(all(ismember(visit,[1 2])) && all(str2double(primary(:,7))==6) && all(ismember(correct,0:6)), ...
    'Each assessment requires an integer score and six WM5 trials.');
indices = sub2ind([numel(ids),2],participant,visit);
assert(numel(indices)==2*numel(ids) && numel(unique(indices))==numel(indices), ...
    'Each primary participant must have exactly one count for each assessment.');
paired = zeros(numel(ids),2);
paired(indices) = correct;
included = sj & ismember(roster(:,4),{'training','waitlist'});
arms = roster(included,4);
before = paired(included,1);
after = paired(included,2);
end

function [r,sums,mass] = armSummary(name,arms,before,after,people)
take = strcmp(arms,name);
w = people(take);
change = after(take)-before(take);
r = emptyRow(name);
r.n = sum(w);
assert(r.n>=2,'Need at least two participants in each original assignment arm.');
r.trials_per_assessment = 6*r.n;
r.before_correct = sum(w.*before(take));
r.after_correct = sum(w.*after(take));
r.before_pct = 100*r.before_correct/r.trials_per_assessment;
r.after_pct = 100*r.after_correct/r.trials_per_assessment;
r.change_pp = 100*sum(w.*change)/r.trials_per_assessment;
r.improved = sum(w(change>0));
r.unchanged = sum(w(change==0));
r.declined = sum(w(change<0));
% Bootstrap by sampling whole children within this arm. The polynomial for
% one draw has a coefficient for each paired change. Its nth power gives
% the probability of every possible resampled sum, without Monte Carlo draws.
first = min(change);
oneChild = accumarray(change-first+1,w)/r.n;
mass = 1;
for rep=1:r.n
    mass = conv(mass,oneChild(:).');
end
sums = r.n*first + (0:numel(mass)-1);
interval = percentiles(sums*100/r.trials_per_assessment,mass);
r.ci_low_pp = interval(1);
r.ci_high_pp = interval(2);
end

function q = percentiles(values,probabilities)
total = sum(probabilities);
assert(abs(total-1)<1e-10 && all(probabilities>=0),'Invalid bootstrap probability mass.');
cum = cumsum(probabilities(:))/total;
q = [values(find(cum>=0.025,1)), values(find(cum>=0.975,1))];
end

function r = emptyRow(label)
r = struct('measure',label,'n',NaN,'trials_per_assessment',NaN,'before_correct',NaN, ...
    'after_correct',NaN,'before_pct',NaN,'after_pct',NaN,'change_pp',NaN, ...
    'ci_low_pp',NaN,'ci_high_pp',NaN,'improved',NaN,'unchanged',NaN,'declined',NaN);
end

function rows = readFields(path,required)
% Unquoted TSVs with UTF-8 text and opaque participant keys.
fid = fopen(path,'rt','n','UTF-8');
assert(fid>=0,'Cannot open input TSV.');
guard = onCleanup(@() fclose(fid)); %#ok<NASGU>
line = fgetl(fid);
assert(ischar(line),'Missing TSV header.');
header = strsplit(strrep(line,char(13),''),char(9),'CollapseDelimiters',false);
[ok,idx] = ismember(required,header);
assert(all(ok) && numel(unique(header))==numel(header),'Missing or repeated input column.');
rows = cell(0,numel(required));
line = fgetl(fid);
while ischar(line)
    cols = strsplit(strrep(line,char(13),''),char(9),'CollapseDelimiters',false);
    assert(numel(cols)==numel(header),'Malformed TSV row.');
    rows(end+1,:) = cols(idx); %#ok<AGROW>
    line = fgetl(fid);
end
assert(feof(fid) && ~isempty(rows),'Missing input records or failed read.');
end

function exportResults(rows,path,inputs)
% Protect source files, then use the repository's atomic UTF-8 writer.
dest = javaObject('java.io.File',char(path));
for k=1:numel(inputs)
    source = javaObject('java.io.File',char(inputs{k}));
    assert(~strcmp(char(dest.getCanonicalPath()),char(source.getCanonicalPath())), ...
        'Choose an output path different from the input tables.');
end
columns = fieldnames(rows);
out = cell(numel(rows)+1,1);
out{1} = strjoin(columns.',char(9));
for k=1:numel(rows)
    fields = struct2cell(rows(k));
    fields(2:end) = cellfun(@(v) sprintf('%.12g',v),fields(2:end),'UniformOutput',false);
    out{k+1} = strjoin(fields.',char(9));
end
olesen.writeText([strjoin(out,char(10)),char(10)],path);
end
