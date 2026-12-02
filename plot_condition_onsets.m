function [fig, onsets] = plot_condition_onsets(eventLogPath, outputPath)
%PLOT_CONDITION_ONSETS Draw the Olesen condition onsets shown in Figure 1b.
%   [fig, onsets] = plot_condition_onsets(eventLogPath) reads one run's
%   Presentation event log. The table records trial, condition and onset_s.
%   Supply a PDF or PNG path as a second argument to export the figure.
%   Keep source logs and any participant-level exports outside the repository.

arguments
    eventLogPath (1,1) string
    outputPath (1,1) string = ""
end

conditions = ["Control"; "WM3"; "WM5"];
onsets = readConditionOnsets(eventLogPath, conditions);

fig = figure('Name', 'Olesen condition onsets', 'Color', 'white', ...
    'Position', [100 100 740 360]);
ax = axes('Parent', fig);
hold(ax, 'on');
box(ax, 'on');
grid(ax, 'on');
palette = [
    0.0000 0.4470 0.7410
    0.8500 0.3250 0.0980
    0.9290 0.6940 0.1250
    0.4940 0.1840 0.5560
    0.4660 0.6740 0.1880
    0.3010 0.7450 0.9330
    0.6350 0.0780 0.1840
];

% Colors advance by condition, then by trial within that condition.
colorIndex = 0;
for lane = 1:numel(conditions)
    laneOnsets = onsets.onset_s(onsets.condition == conditions(lane));
    for onset = laneOnsets.'
        color = palette(mod(colorIndex, size(palette, 1)) + 1, :);
        line(ax, [onset onset], lane + [-0.34 0.34], 'Color', color, 'LineWidth', 3);
        colorIndex = colorIndex + 1;
    end
end

xlim(ax, [0, 10 * ceil((max(onsets.onset_s) + 18) / 10)]);
ylim(ax, [0.5, numel(conditions) + 0.5]);
yticks(ax, 1:numel(conditions));
yticklabels(ax, conditions);
xlabel(ax, 'Time (s)');
title(ax, 'Example session: Condition onsets');

if outputPath ~= ""
    exportgraphics(fig, outputPath);
end
end

function onsets = readConditionOnsets(path, conditions)
% Presentation stores event time in 0.1 ms ticks in column five.
lines = regexp(fileread(path), '\r\n|\n|\r', 'split');
labels = conditions + "-task";
condition = strings(numel(lines), 1);
ticks = zeros(numel(lines), 1);
n = 0;

for i = 1:numel(lines)
    fields = strsplit(lines{i}, sprintf('\t'), 'CollapseDelimiters', false);
    if numel(fields) < 4 || ~strcmp(fields{3}, 'Manual')
        continue
    end
    [isMarker, labelIndex] = ismember(string(fields{4}), labels);
    if ~isMarker
        continue
    end
    assert(numel(fields) >= 5 && ~isempty(regexp(fields{5}, '^\d+$', 'once')), ...
        'Invalid timestamp for a condition onset on log line %d.', i);
    n = n + 1;
    condition(n) = conditions(labelIndex);
    ticks(n) = str2double(fields{5});
end

assert(n > 0, 'No condition-onset markers found. Select a Presentation event log.');
condition = condition(1:n);
onset_s = ticks(1:n) / 10000;
assert(all(isfinite(onset_s)) && all(diff(onset_s) >= 0), ...
    'Condition-onset times must be finite and nondecreasing.');
trial = (1:n).';
onsets = table(trial, condition, onset_s);
end
