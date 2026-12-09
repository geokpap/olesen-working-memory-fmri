function summary = olesen_export_trial_workbook(trialFile, workbookFile, splitVisits)
% Export the primary-window WM3 and WM5 trial rows to a workbook.
%   olesen_export_trial_workbook(trialFile, workbookFile) writes eight sheets.
%   Pass false as the third input to combine the visits into four sheets.
%   Use a pseudonymized trial TSV from the matched two-run sample.

arguments
    trialFile (1,1) string
    workbookFile (1,1) string
    splitVisits (1,1) logical = true
end

assert(isfile(trialFile), 'Trial file not found: %s', trialFile);
[outputFolder, ~, extension] = fileparts(workbookFile);
assert(strcmpi(extension, ".xlsx"), 'The output filename must end in .xlsx.');
assert(~isfile(workbookFile), 'Choose a new output workbook: %s', workbookFile);
if strlength(outputFolder) == 0
    outputFolder = string(pwd);
end
if ~isfolder(outputFolder)
    [madeFolder, message] = mkdir(outputFolder);
    assert(madeFolder, '%s', message);
end

columns = ["group","subject","visit","condition","run","trial","correct","target","response"];
options = detectImportOptions(trialFile, 'FileType', 'text', 'Delimiter', char(9));
available = string(options.VariableNames);
assert(all(ismember(columns, available)), 'The TSV is missing required trial columns.');
textColumns = ["group","subject","condition","target","response"];
if ismember("window", available)
    textColumns(end+1) = "window";
end
options = setvartype(options, textColumns, 'string');
options = setvartype(options, ["visit","run","trial","correct"], 'double');
trials = readtable(trialFile, options);
if ismember("window", available)
    primary = ismember(upper(strip(trials.window)), ["MB34","MB34_VS_ALL"]);
    trials = trials(primary, :);
end
trials = trials(ismember(trials.condition, ["WM3","WM5"]), cellstr(columns));
assert(all(ismember(trials.group, ["ALL","MB"])), 'Expected ALL and MB diagnosis labels.');
assert(all(ismember(trials.visit, [1,2])), 'Expected visits 1 and 2.');
assert(all(~ismissing(trials.subject) & trials.subject ~= ""), 'A participant code is missing.');
assert(height(unique(trials(:, {'group','subject','visit','run','trial'}))) == height(trials), ...
    'The input contains a duplicated trial.');

trials.recalled_targets = strings(height(trials), 1);
trials.missed_targets = strings(height(trials), 1);
trials.recalled_count = zeros(height(trials), 1);
trials.target_count = zeros(height(trials), 1);
for row = 1:height(trials)
    target = jsondecode(char(trials.target(row)));
    response = jsondecode(char(trials.response(row)));
    expectedTargets = str2double(extractAfter(trials.condition(row), 2));
    assert(numel(target) == expectedTargets && numel(unique(target)) == expectedTargets, ...
        'Invalid target sequence on scored trial row %d.', row);
    recalled = ismember(target, response);
    trials.recalled_targets(row) = locationList(target(recalled));
    trials.missed_targets(row) = locationList(target(~recalled));
    trials.recalled_count(row) = nnz(recalled);
    trials.target_count(row) = numel(target);
end

pendingWorkbook = string(tempname(outputFolder)) + ".xlsx";
cleanup = onCleanup(@() removeTemporaryWorkbook(pendingWorkbook)); %#ok<NASGU>
sheetNames = strings(0, 1);
rowCounts = zeros(0, 1);
for group = ["ALL","MB"]
    for condition = ["WM5","WM3"]
        name = group + " " + condition;
        conditionRows = trials(trials.group == group & trials.condition == condition, :);
        if splitVisits
            assessments = ["Earlier","Later"];
            for visit = [1,2]
                sheet = name + " " + assessments(visit);
                rows = conditionRows(conditionRows.visit == visit, :);
                [sheetNames, rowCounts] = writeSheet(pendingWorkbook, sheet, rows, sheetNames, rowCounts);
            end
        else
            [sheetNames, rowCounts] = writeSheet(pendingWorkbook, name, conditionRows, sheetNames, rowCounts);
        end
    end
end
assert(sum(rowCounts) == height(trials), 'The workbook sheet counts do not match the trial table.');
assert(~isfile(workbookFile), 'The output workbook already exists: %s', workbookFile);
[moved, message] = movefile(pendingWorkbook, workbookFile);
assert(moved, '%s', message);
summary = table(sheetNames, rowCounts, 'VariableNames', {'sheet','trials'});
end

function text = locationList(values)
if isempty(values)
    text = "[]";
    return
end
text = "[" + strjoin(string(values(:).'), ", ") + "]";
end

function [names, counts] = writeSheet(path, name, rows, names, counts)
assert(~isempty(rows), 'No trials were found for %s.', name);
writetable(rows, path, 'Sheet', name, 'WriteVariableNames', true);
names(end+1,1) = name;
counts(end+1,1) = height(rows);
end

function removeTemporaryWorkbook(path)
if isfile(path)
    delete(path);
end
end
