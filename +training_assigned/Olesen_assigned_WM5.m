function results = Olesen_assigned_WM5(countsFile, rosterFile, outFile)
% Exact WM5 recall change by diagnosis among training-assigned participants.
% Olesen_assigned_WM5('transitions',transitionFile,outFile) replays the
% assigned-group results directly from the distributed anonymous frequency table.
% Its fields are group, before_correct, after_correct and people.
% results = Olesen_assigned_WM5(countsFile, rosterFile, outFile)
% Two UTF-8 TSVs are required. Use unquoted fields and stable subject keys.
%   countsFile: window, subject, group, visit, condition, correct, n.
%               MB34 is the intervention window. Visits 1 and 2 are paired.
%   rosterFile: subject, group, protocol, assignment, include.
%               Supply every primary participant once, after assignment audit.
%               Use training, waitlist, not_enrolled or unknown and 1/0.
% Omit outFile to return only the aggregate structure. A supplied output path
% receives one TSV with group summaries and ALL-minus-MB change, in percentage
% points. The unrestricted comparison is a descriptive benchmark. No IDs are
% exported. The calculation uses base MATLAB and also runs in GNU Octave.
if nargin < 3, outFile = ''; end
if strcmp(countsFile,'transitions')
    [paired,diagnosis] = fromTransitions(rosterFile);
    results = summarize('training_assigned',paired,diagnosis,true);
    if ~isempty(outFile), exportRows(results,outFile,rosterFile,rosterFile); end
    return
end
counts = readColumns(countsFile,{'window','subject','group','visit','condition','correct','n'});
roster = readColumns(rosterFile,{'subject','group','protocol','assignment','include'});
assert(~isempty(roster) && all(~cellfun(@isempty,roster(:,1))) && ...
    numel(unique(roster(:,1)))==size(roster,1),'Each roster subject must appear exactly once.');
assert(all(ismember(roster(:,2),{'ALL','MB'})) && ...
    all(ismember(roster(:,3),{'COGTRN','SJMB12'})),'Unexpected diagnosis or protocol.');
assert(all(ismember(roster(:,4),{'training','waitlist','not_enrolled','unknown'})) && ...
    all(ismember(roster(:,5),{'0','1'})),'Unexpected assignment or inclusion code.');
included = strcmp(roster(:,5),'1');
assert(isequal(included,strcmp(roster(:,4),'training')), ...
    'All and only training-assigned participants should be included, regardless of adherence.');
% Use roster order only to bind the two visits; resampling uses change counts.
primary = counts(strcmp(counts(:,1),'MB34') & strcmp(counts(:,5),'WM5'),:);
[found,person] = ismember(primary(:,2),roster(:,1));
assert(~isempty(primary) && all(found),'Every primary WM5 subject needs an audited roster entry.');
assert(all(strcmp(primary(:,3),roster(person,2))),'Diagnosis differs between the input files.');
visit = str2double(primary(:,4));
correct = str2double(primary(:,6));
nTrials = str2double(primary(:,7));
assert(all(ismember(visit,[1 2])) && all(nTrials==6) && ...
    all(isfinite(correct) & correct==fix(correct) & correct>=0 & correct<=nTrials), ...
    'Expected visits 1 and 2, each with six observed WM5 trials and integer successes from 0 to 6.');
cellIndex = sub2ind([size(roster,1) 2],person,visit);
assert(numel(unique(cellIndex))==numel(cellIndex) && numel(cellIndex)==2*size(roster,1), ...
    'Every audited subject must have exactly one WM5 count per primary visit.');
paired = zeros(size(roster,1),2);
paired(cellIndex) = correct;

results = summarize('training_assigned',paired(included,:),roster(included,2),true);
benchmark = summarize('full_cohort_benchmark',paired,roster(:,2),false);
results = [results; benchmark];
if ~isempty(outFile), exportRows(results,outFile,countsFile,rosterFile); end
end

function [paired,diagnosis] = fromTransitions(path)
% Each anonymous before/after combination has a frequency within diagnosis.
T = readColumns(path,{'group','before_correct','after_correct','people'});
[valid,group] = ismember(T(:,1),{'ALL','MB'});
xy = [str2double(T(:,2)),str2double(T(:,3))]; n = str2double(T(:,4));
assert(~isempty(T) && all(valid) && all(isfinite(xy(:)) & xy(:)==fix(xy(:)) & ...
    xy(:)>=0 & xy(:)<=6) && all(isfinite(n) & n==fix(n) & n>0), ...
    'Invalid group, response counts or frequency in transition table.');
assert(size(unique([group,xy],'rows'),1)==size(T,1),'Repeated diagnosis and transition.');
row = repelem((1:size(T,1))',n);
paired = xy(row,:); diagnosis = T(row,1);
end

function rows = summarize(subset,paired,diagnosis,withInterval)
nTrials = 6;
groups = {'ALL','MB'};
row = struct('subset',subset,'measure','','n_ALL',sum(strcmp(diagnosis,'ALL')), ...
    'n_MB',sum(strcmp(diagnosis,'MB')),'earlier_pct',NaN,'later_pct',NaN, ...
    'change_pp',NaN,'ci_low_pp',NaN,'ci_high_pp',NaN);
assert(min(row.n_ALL,row.n_MB)>=2,'Need at least two paired participants per diagnosis.');
rows = repmat(row,3,1);
support = cell(2,1); probability = cell(2,1);
for g = 1:2
    xy = paired(strcmp(diagnosis,groups{g}),:);
    change = xy(:,2)-xy(:,1);
    rows(g).measure = groups{g};
    rows(g).earlier_pct = 100*mean(xy(:,1))/nTrials;
    rows(g).later_pct = 100*mean(xy(:,2))/nTrials;
    rows(g).change_pp = 100*mean(change)/nTrials;
    if withInterval
        [support{g},probability{g}] = sumDistribution(change);
        ci = percentiles(support{g},probability{g})*100/(numel(change)*nTrials);
        rows(g).ci_low_pp = ci(1); rows(g).ci_high_pp = ci(2);
    end
end
rows(3).measure = 'ALL_minus_MB';
rows(3).change_pp = rows(1).change_pp-rows(2).change_pp;
if withInterval
    % nMB*S_ALL - nALL*S_MB is integer. Aggregate the probability of every
    % pair of independent resampled sums at each point on that common grid.
    contrast = row.n_MB*support{1}(:) - row.n_ALL*support{2}(:).';
    weight = probability{1}(:)*probability{2}(:).';
    offset = min(contrast(:));
    mass = accumarray(contrast(:)-offset+1,weight(:));
    ci = percentiles(offset+(0:numel(mass)-1),mass)*100/(row.n_ALL*row.n_MB*nTrials);
    rows(3).ci_low_pp = ci(1); rows(3).ci_high_pp = ci(2);
end
end

function [support,p] = sumDistribution(change)
% One draw selects a complete child's paired change with equal probability.
% Convolving this distribution n times enumerates the empirical bootstrap.
n = numel(change); first = min(change);
single = accumarray(change-first+1,1,[max(change)-first+1 1])/n;
p = 1;
for k = 1:n, p = conv(p,single(:).'); end
support = n*first+(0:numel(p)-1);
end

function ci = percentiles(support,p)
% Inverse CDF of the discrete bootstrap distribution at 2.5% and 97.5%.
total = sum(p);
assert(abs(total-1)<1e-10 && all(p>=0),'Invalid bootstrap probability distribution.');
F = cumsum(p)/total;
ci = [support(find(F>=.025,1)),support(find(F>=.975,1))];
end

function cells = readColumns(path,required)
fid = fopen(path,'rt','n','UTF-8'); assert(fid>=0,'Cannot open input TSV.');
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
first = fgetl(fid); assert(ischar(first),'Empty TSV.');
header = strsplit(strrep(first,char(13),''),sprintf('\t'),'CollapseDelimiters',false);
[found,columns] = ismember(required,header);
assert(all(found) && numel(unique(header))==numel(header),'Missing or duplicate TSV header.');
cells = cell(0,numel(required));
line = fgetl(fid);
while ischar(line)
    fields = strsplit(strrep(line,char(13),''),sprintf('\t'),'CollapseDelimiters',false);
    assert(numel(fields)==numel(header),'Inconsistent TSV row width.');
    cells(end+1,:) = fields(columns); %#ok<AGROW>
    line = fgetl(fid);
end
assert(feof(fid)~=0,'Unexpected TSV read failure.');
end

function exportRows(rows,path,countsFile,rosterFile)
% Write aggregate records only. A same-directory staging file prevents a
% partially written result from replacing an existing aggregate table.
path = canonicalPath(path);
assert(~any(strcmp(path,{canonicalPath(countsFile),canonicalPath(rosterFile)})),'Choose a separate output file.');
folder = fileparts(path); assert(isfolder(folder),'Create the output folder before writing.');
staged = tempname(folder); cleanup = onCleanup(@() deleteIfPresent(staged)); %#ok<NASGU>
fid = fopen(staged,'wt','n','UTF-8'); assert(fid>=0,'Cannot write result.');
try
    fprintf(fid,'subset\tmeasure\tn_ALL\tn_MB\tearlier_pct\tlater_pct\tchange_pp\tci_low_pp\tci_high_pp\n');
    for i=1:numel(rows)
        r=rows(i);
        fprintf(fid,'%s\t%s\t%d\t%d\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\n', ...
            r.subset,r.measure,r.n_ALL,r.n_MB,r.earlier_pct,r.later_pct,r.change_pp,r.ci_low_pp,r.ci_high_pp);
    end
    [message,err]=ferror(fid); assert(err==0,'%s',message);
catch ex
    fclose(fid); rethrow(ex)
end
assert(fclose(fid)==0,'Output close failed.');
[ok,msg] = movefile(staged,path,'f'); assert(ok,'%s',msg);
end

function path = canonicalPath(path)
file = javaObject('java.io.File',char(path)); path = char(file.getCanonicalPath());
end

function deleteIfPresent(path)
if isfile(path), delete(path); end
end
