function result = olesen_wm_memory_components(trialFile, planFile)
% Reproduce the primary Olesen WM3/WM5 location and relative-order analyses.
%   result = olesen_wm_memory_components(trialFile)
%   result = olesen_wm_memory_components(trialFile, planFile)
%
% trialFile is the authorized, scored MB34 TSV or CSV. Visit 1 is earlier.
% planFile is the original resampling MAT file, supplied separately. The
% default is olesen_MB34_resampling.mat in the analysis script's folder.
% Preserve the original sort order of participant codes within each diagnosis.

arguments
    trialFile (1,1) string = ""
    planFile (1,1) string = ""
end

if strlength(trialFile) == 0
    [name, folder] = uigetfile({'*.tsv;*.csv', 'Scored trial tables'}, ...
        'Select the primary-window scored trial table');
    assert(~isequal(name, 0), 'Select the primary-window trial table to continue.');
    trialFile = fullfile(folder, name);
end
if strlength(planFile) == 0
    planFile = fullfile(fileparts(mfilename('fullpath')), 'olesen_MB34_resampling.mat');
end
assert(isfile(planFile), 'Supply the saved resampling file as planFile: %s', planFile);
plan = load(planFile, 'permutation_masks', 'bootstrap_mb', 'bootstrap_all');
assert(all(isfield(plan, {'permutation_masks','bootstrap_mb','bootstrap_all'})), ...
    'The resampling MAT file is missing required arrays.');
assert(isequal(size(plan.permutation_masks), [199999 4]) && ...
       isequal(size(plan.bootstrap_mb), [20000 22 4]) && ...
       isequal(size(plan.bootstrap_all), [20000 17 4]), ...
    'The resampling arrays do not match the primary-window plan.');
assert(all(plan.bootstrap_mb(:) >= 1 & plan.bootstrap_mb(:) <= 22) && ...
       all(plan.bootstrap_all(:) >= 1 & plan.bootstrap_all(:) <= 17), ...
    'The saved bootstrap indices are out of range.');

trials = readTrials(trialFile);
fprintf('Scoring %d WM3 and WM5 trials from the 39 primary-window participants.\n', height(trials));
trials = scoreTrials(trials);
scores = poolScores(trials);
tests = makeTests(scores, plan);
counts = countMisordering(trials);
result = struct('tests', tests, 'misordering', counts);

disp(tests);
disp(counts);
fprintf('%d of %d WM5 trials contained exactly the five targets in a different order.\n', ...
    counts.misordered_trials(end), counts.wm5_trials(end));
fprintf('%d ALL and %d MB participants had both response types at both visits.\n', ...
    counts.both_types_at_both_visits(1), counts.both_types_at_both_visits(2));
end

function trials = readTrials(trialFile)
assert(isfile(trialFile), 'Trial table not found: %s', trialFile);
[~, ~, extension] = fileparts(trialFile);
if strcmpi(extension, '.tsv')
    delimiter = char(9);
else
    assert(strcmpi(extension, '.csv'), 'Use a TSV or CSV trial table.');
    delimiter = ',';
end
options = detectImportOptions(trialFile, 'FileType', 'text', 'Delimiter', delimiter);
fields = string(options.VariableNames);
required = ["group","subject","visit","condition","target","response"];
assert(all(ismember(required, fields)), ...
    'The trial table must contain group, subject, visit, condition, target and response.');
textColumns = intersect(fields, ["window","group","subject","condition","target","response"]);
options = setvartype(options, textColumns, 'string');
trials = readtable(trialFile, options);
if ismember("window", fields)
    trials = trials(ismember(upper(strip(trials.window)), ["MB34","MB34_VS_ALL"]), :);
end
trials.group = upper(strip(trials.group));
trials.subject = strip(trials.subject);
trials.condition = upper(strip(trials.condition));
trials.visit = str2double(string(trials.visit));
trials = trials(ismember(trials.condition, ["WM3","WM5"]), :);
assert(all(ismember(trials.group, ["ALL","MB"]) & ismember(trials.visit, [1,2])) && ...
       all(~ismissing(trials.subject) & trials.subject ~= ""), ...
    'A trial has a missing participant code, unexpected diagnosis, or invalid visit.');
assert(numel(unique(trials.subject)) == 39 && ...
       numel(unique(trials.subject(trials.group == "ALL"))) == 17 && ...
       numel(unique(trials.subject(trials.group == "MB"))) == 22, ...
    'Use the primary intervention window with 17 ALL and 22 MB participants.');
keys = {'group','subject','visit','condition'};
cells = findgroups(trials(:, keys));
perVisit = splitapply(@numel, trials.visit, cells);
assert(numel(perVisit) == 156 && all(perVisit == 6), ...
    'Expected six trials per participant, visit and memory load.');

if all(ismember(["run","trial"], fields))
    trials.run = str2double(string(trials.run));
    keys = {'group','subject','visit','run','trial'};
    assert(height(unique(trials(:, keys))) == height(trials), 'Duplicate trial in the input.');
    cells = findgroups(trials(:, {'group','subject','visit','condition','run'}));
    perRun = splitapply(@numel, trials.run, cells);
    assert(all(ismember(trials.run, [1,2])) && numel(perRun) == 312 && all(perRun == 3), ...
        'Expected three trials per condition in each of the two analyzed runs.');
end
end

function trials = scoreTrials(trials)
n = height(trials);
trials.target_n = zeros(n, 1);
trials.location_hits = zeros(n, 1);
trials.eligible_pairs = zeros(n, 1);
trials.ordered_pairs = zeros(n, 1);
trials.exact = false(n, 1);
trials.misordered = false(n, 1);
for row = 1:n
    target = locations(trials.target(row));
    response = locations(trials.response(row));
    load = str2double(extractAfter(trials.condition(row), 2));
    assert(numel(target) == load && numel(unique(target)) == load, ...
        'Trial %d has a target inconsistent with its working-memory load.', row);
    if ~isempty(response)
        response = response([true, diff(response) ~= 0]);
    end

    [found, firstPosition] = ismember(target, response);
    appearances = sum(response(:) == target, 1);
    positions = firstPosition(appearances == 1);
    nEligible = numel(positions);
    trials.target_n(row) = load;
    trials.location_hits(row) = nnz(found);
    trials.eligible_pairs(row) = nEligible * (nEligible - 1) / 2;
    trials.ordered_pairs(row) = nnz(triu(positions(:) < positions(:).', 1));
    trials.exact(row) = isequal(response, target);
    trials.misordered(row) = load == 5 && ~trials.exact(row) && ...
        isequal(sort(response), sort(target));
end
if ismember('correct', trials.Properties.VariableNames)
    expected = str2double(string(trials.correct));
    assert(all(expected == double(trials.exact)), 'Exact scores disagree with the input table.');
end
end

function values = locations(raw)
assert(~ismissing(raw), 'Use [] for a completed omission.');
values = jsondecode(char(raw));
assert(isnumeric(values) && (isvector(values) || isempty(values)) && ...
    all(ismember(values, 1:16)), 'Expected a JSON array of task-grid locations.');
values = double(values(:).');
end

function scores = poolScores(trials)
[cells, scores] = findgroups(trials(:, {'group','subject','visit','condition'}));
total = splitapply(@sum, trials.target_n, cells);
hits = splitapply(@sum, trials.location_hits, cells);
eligible = splitapply(@sum, trials.eligible_pairs, cells);
ordered = splitapply(@sum, trials.ordered_pairs, cells);
scores.location = 100 * hits ./ total;
scores.order = 100 * ordered ./ eligible;
end

function tests = makeTests(scores, plan)
rows = cell(12, 10);
index = 0;
for condition = ["WM3","WM5"]
    for metric = ["location","order"]
        index = index + 1;
        mb = pairedChanges(scores, condition, metric, "MB");
        allGroup = pairedChanges(scores, condition, metric, "ALL");
        assert(numel(mb) == 22 && numel(allGroup) == 17 && ...
               all(isfinite(mb)) && all(isfinite(allGroup)), ...
            'The saved resampling plan requires complete pairs for all 39 participants.');
        bootMB = bootstrapMeans(mb, plan.bootstrap_mb(:,:,index));
        bootALL = bootstrapMeans(allGroup, plan.bootstrap_all(:,:,index));
        ciMB = percentile95(bootMB);
        ciALL = percentile95(bootALL);
        ciBetween = percentile95(bootALL - bootMB);
        permutationP = permutationTest(mb, allGroup, plan.permutation_masks(:,index));

        offset = 3 * (index - 1);
        rows(offset+1,:) = {condition, metric, "MB_change", 22, 0, mean(mb), ...
            ciMB(1), ciMB(2), exactSignFlip(mb), "exact_participant_sign_flip"};
        rows(offset+2,:) = {condition, metric, "ALL_change", 0, 17, mean(allGroup), ...
            ciALL(1), ciALL(2), exactSignFlip(allGroup), "exact_participant_sign_flip"};
        rows(offset+3,:) = {condition, metric, "ALL_minus_MB_change", 22, 17, ...
            mean(allGroup) - mean(mb), ciBetween(1), ciBetween(2), ...
            permutationP, "studentized_participant_label_permutation"};
    end
end
tests = cell2table(rows, 'VariableNames', ...
    {'condition','metric','comparison','n_MB','n_ALL','estimate_pp', ...
     'ci_low_pp','ci_high_pp','p_raw','method'});
[sortedP, ranks] = sort(tests.p_raw);
adjusted = zeros(height(tests), 1);
factors = (height(tests):-1:1).';
adjusted(ranks) = min(1, cummax(sortedP .* factors));
tests.p_holm = adjusted;
end

function delta = pairedChanges(scores, condition, metric, diagnosis)
q = scores(scores.group == diagnosis & scores.condition == condition, :);
first = sortrows(q(q.visit == 1, :), 'subject');
last = sortrows(q(q.visit == 2, :), 'subject');
assert(isequal(first.subject, last.subject), 'Visit pairs are incomplete.');
delta = last.(metric) - first.(metric);
end

function means = bootstrapMeans(data, indices)
sampled = reshape(data(indices(:)), size(indices));
means = mean(sampled, 2);
end

function interval = percentile95(values)
values = sort(values(:));
positions = 1 + (numel(values) - 1) * [0.025; 0.975];
left = floor(positions);
right = ceil(positions);
fraction = positions - left;
interval = values(left) + fraction .* (values(right) - values(left));
end

function probability = exactSignFlip(delta)
nonzero = delta(abs(delta) > 1e-12);
observed = abs(sum(nonzero));
sums = 0;
for amount = nonzero(:).'
    sums = [sums + amount; sums - amount]; %#ok<AGROW>
end
probability = nnz(abs(sums) >= observed - 1e-9) / numel(sums);
end

function probability = permutationTest(mb, allGroup, masks)
% Each packed bit corresponds to one subject, with sorted MB followed by ALL.
% The bits identify the subjects assigned to the permuted MB group.
nMB = numel(mb);
nALL = numel(allGroup);
values = [mb; allGroup];
squares = values.^2;
total = sum(values);
totalSquares = sum(squares);
observed = abs(studentized(mean(allGroup) - mean(mb), var(mb) / nMB + var(allGroup) / nALL));
masks = uint64(masks);
extreme = 0;
batchSize = 4096;
for first = 1:batchSize:numel(masks)
    batch = masks(first:min(first + batchSize - 1, numel(masks)));
    member = false(numel(batch), numel(values));
    for subject = 1:numel(values)
        member(:,subject) = logical(bitget(batch, subject));
    end
    assert(all(sum(member, 2) == nMB), 'A permutation mask has an unexpected MB group size.');

    members = double(member);
    sumMB = members * values;
    squaresMB = members * squares;
    sumALL = total - sumMB;
    squaresALL = totalSquares - squaresMB;
    varMB = max(0, (squaresMB - sumMB.^2 / nMB) / (nMB - 1));
    varALL = max(0, (squaresALL - sumALL.^2 / nALL) / (nALL - 1));
    permuted = studentized(sumALL / nALL - sumMB / nMB, varMB / nMB + varALL / nALL);
    extreme = extreme + nnz(abs(permuted) >= observed - 1e-9);
end
probability = (extreme + 1) / (numel(masks) + 1);
end

function statistic = studentized(difference, variance)
statistic = zeros(size(difference));
positive = variance > 1e-20;
statistic(positive) = difference(positive) ./ sqrt(variance(positive));
constantDifference = ~positive & abs(difference) >= 1e-10;
statistic(constantDifference) = sign(difference(constantDifference)) * Inf;
end

function counts = countMisordering(trials)
group = ["ALL";"MB";"Overall"];
wm5 = trials(trials.condition == "WM5", :);
wm5_trials = zeros(3, 1);
misordered_trials = zeros(3, 1);
both_types_at_both_visits = zeros(3, 1);
for i = 1:2
    subset = wm5(wm5.group == group(i), :);
    wm5_trials(i) = height(subset);
    misordered_trials(i) = nnz(subset.misordered);
    people = unique(subset.subject);
    for person = people(:).'
        rows = subset(subset.subject == person, :);
        first = rows.visit == 1;
        later = rows.visit == 2;
        bothVisits = any(rows.exact(first)) && any(rows.misordered(first)) && ...
                     any(rows.exact(later)) && any(rows.misordered(later));
        both_types_at_both_visits(i) = both_types_at_both_visits(i) + bothVisits;
    end
end
wm5_trials(3) = sum(wm5_trials(1:2));
misordered_trials(3) = sum(misordered_trials(1:2));
both_types_at_both_visits(3) = sum(both_types_at_both_visits(1:2));
counts = table(group, wm5_trials, misordered_trials, both_types_at_both_visits);
end
