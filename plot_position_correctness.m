function [fig, trials] = plot_position_correctness(performancePath, run, outputPath, expectedCounts)
%PLOT_POSITION_CORRECTNESS Plot submitted selections from one Olesen run.
%   [fig, trials] = plot_position_correctness(logPath, run)
%   [fig, trials] = behavior_scoring.plot_position_correctness(logPath, run)
%   Supply a PDF or PNG path as the third argument to save the figure.
%   For a reviewed nonstandard run, supply [Control WM3 WM5] trial counts.
%   Keep logs and any saved figure outside the repository.

arguments
    performancePath (1,1) string
    run (1,1) double {mustBeMember(run, [1 2 3])}
    outputPath (1,1) string = ""
    expectedCounts (1,3) double {mustBeInteger, mustBeNonnegative} = [6 3 3]
end

records = readPerformanceLog(performancePath, run, expectedCounts);
trial = (1:numel(records)).';
condition = string({records.condition}).';
target = {records.target}.';
response = {records.response}.';
expectedSelections = cellfun(@numel, target);
actualSelections = cellfun(@numel, response);

shortLabel = lower(condition);
shortLabel(condition == "Control") = "ctrl";
matchColor = [0.05 0.55 0.23];
mismatchColor = [0.83 0.12 0.13];
positionColors = [mismatchColor; matchColor];
targetColor = [0.13 0.17 0.61];
edgeColor = [0.18 0.18 0.18];

fig = figure('Name', 'Olesen per-position correctness', 'Color', 'white', ...
    'Position', [100 100 740 375]);
ax = axes('Parent', fig);
hold(ax, 'on');
positionMatches = cell(size(trial));
scoredResponse = cell(size(trial));
exactCorrect = false(size(trial));

for i = 1:numel(trial)
    submitted = response{i};
    compared = min(actualSelections(i), expectedSelections(i));
    matches = false(size(submitted));
    matches(1:compared) = submitted(1:compared) == target{i}(1:compared);
    positionMatches{i} = matches;

    % The model collapses adjacent repeats before scoring the whole sequence.
    if isempty(submitted)
        scoredResponse{i} = submitted;
    else
        scoredResponse{i} = submitted([true, diff(submitted) ~= 0]);
    end
    exactCorrect(i) = isequal(scoredResponse{i}, target{i});

    for j = 1:actualSelections(i)
        rectangle(ax, 'Position', [i - 0.46, j - 1, 0.92, 1], ...
            'FaceColor', positionColors(1 + matches(j), :), 'EdgeColor', edgeColor);
    end
end

targetLine = plot(ax, trial, expectedSelections, 'Color', targetColor, 'LineWidth', 2.6);
matchKey = plot(ax, NaN, NaN, 's', 'MarkerFaceColor', matchColor, 'MarkerEdgeColor', edgeColor);
mismatchKey = plot(ax, NaN, NaN, 's', 'MarkerFaceColor', mismatchColor, 'MarkerEdgeColor', edgeColor);
yMax = max([expectedSelections; actualSelections]);
xlim(ax, [0.5, numel(trial) + 0.5]);
ylim(ax, [0, yMax + 0.12]);
xticks(ax, trial);
xticklabels(ax, shortLabel);
yticks(ax, 0:yMax);
box(ax, 'on');
xlabel(ax, 'Trial type');
ylabel(ax, '# selections');
title(ax, 'Example session: Per-position correctness');
legend(ax, [matchKey, mismatchKey, targetLine], ...
    {'Match', 'Mismatch', 'Required selections'}, ...
    'Location', 'southoutside', 'Orientation', 'horizontal', 'Box', 'off');

trials = table(trial, condition, target, response, positionMatches, ...
    expectedSelections, actualSelections, scoredResponse, exactCorrect);
if outputPath ~= ""
    exportgraphics(fig, outputPath);
end
end

function records = readPerformanceLog(path, run, expectedCounts)
% Standalone adaptation of +behavior_scoring/private/performanceLog.m.
raw = fileread(path);
if startsWith(raw, char(65279))
    raw = raw(2:end);
end
lines = regexp(raw, '\r\n|\n|\r', 'split');
titlePattern = '^\s*Olesen[ \t]+Working[ \t]+Memory[ \t]+Task[ \t]*[123]?[ \t]*$';
titles = lines(~cellfun(@(line) isempty(regexpi(line, titlePattern, 'once')), lines));
assert(numel(titles) == 1, 'Expected exactly one Olesen run title.');
runText = regexp(strtrim(titles{1}), '[123]$', 'match', 'once');
if isempty(runText)
    namedRun = 1;
else
    namedRun = str2double(runText);
end
assert(namedRun == run, 'The performance-log title indicates run %d.', namedRun);

records = struct('condition', {}, 'target', {}, 'response', {});
active = false;
responded = false;
for i = 1:numel(lines)
    line = strtrim(lines{i});
    if isempty(line) || ~isempty(regexp(line, '^[-=]+$', 'once'))
        continue
    end
    colon = find(line == ':', 1);
    key = "";
    value = '';
    if ~isempty(colon)
        key = lower(strtrim(string(line(1:colon-1))));
        value = strtrim(line(colon+1:end));
    end
    switch key
        case {"control", "wm"}
            assert(~active, 'Incomplete trial before the next target.');
            target = readSequence(value, false);
            if key == "control"
                assert(isequal(target, 1:5), 'Unexpected Control target.');
                condition = "Control";
            else
                assert(ismember(numel(target), [3 5]), 'Unexpected memory load.');
                condition = "WM" + string(numel(target));
            end
            active = true;
            responded = false;
        case "response"
            assert(active && ~responded, 'Misplaced or duplicate Response.');
            response = readSequence(value, true);
            responded = true;
        case "time"
            assert(active && responded && ~isempty(regexp(value, '^\d+$', 'once')), ...
                'Invalid Time or missing Response.');
            records(end+1) = struct('condition', condition, 'target', target, ...
                'response', response); %#ok<AGROW>
            active = false;
        otherwise
            assert(~active && isempty(records), 'Unrecognized line after trials began.');
    end
end
assert(~active, 'Incomplete final trial.');
conditions = string({records.condition});
observed = [nnz(conditions == "Control"), nnz(conditions == "WM3"), nnz(conditions == "WM5")];
assert(~isempty(records) && isequal(observed, expectedCounts), ...
    'Observed [Control WM3 WM5] counts are [%d %d %d]. Expected [%d %d %d].', ...
    observed(1), observed(2), observed(3), expectedCounts(1), expectedCounts(2), expectedCounts(3));
end

function sequence = readSequence(text, allowEmpty)
if isempty(text)
    assert(allowEmpty, 'Missing target sequence.');
    sequence = zeros(1, 0);
    return
end
assert(~isempty(regexp(text, '^\d+(\s+\d+)*$', 'once')), 'Invalid grid sequence.');
sequence = sscanf(text, '%d').';
assert(all(sequence >= 1 & sequence <= 16), 'Grid positions must be between 1 and 16.');
end
