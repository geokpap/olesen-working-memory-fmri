function [responseFigure, navigationFigure, trials, buttons] = plot_response_navigation( ...
    performancePath, eventPath, run, outputDir)
%PLOT_RESPONSE_NAVIGATION Recreate Olesen manuscript Figures 1d and 1e.
%   [d, e, trials, buttons] = plot_response_navigation(performancePath, eventPath, run)
%   Both logs must come from the same run. Use run number 1, 2, or 3.
%   Supply a private output directory to export both panels as PDFs.
%   Keep logs, trial tables and participant-level figures outside the repository.

arguments
    performancePath (1,1) string
    eventPath (1,1) string
    run (1,1) double {mustBeMember(run, [1 2 3])}
    outputDir (1,1) string = ""
end

performance = readPerformanceLog(performancePath, run);
events = readPresentationLog(eventPath);
conditions = ["Control"; "WM3"; "WM5"];
[trials, buttons] = summarizeRun(performance, events, conditions);

responseFigure = plotResponseWindow(buttons, conditions, height(trials));
navigationFigure = plotNavigationEfficiency(trials, conditions);

if outputDir ~= ""
    if ~isfolder(outputDir)
        mkdir(outputDir);
    end
    exportgraphics(responseFigure, fullfile(outputDir, 'Figure_1d.pdf'));
    exportgraphics(navigationFigure, fullfile(outputDir, 'Figure_1e.pdf'));
end
end

function [trials, buttons] = summarizeRun(performance, events, conditions)
% Match trial order, then reconstruct the cursor from physical button presses.
markers = conditions + "-task";
starts = find(events.kind == "Manual" & ismember(events.code, markers));
condition = string({performance.condition}).';
assert(isequal(erase(events.code(starts), "-task"), condition), ...
    'The event and performance logs have different trial counts or condition order.');

trial = (1:numel(performance)).';
stops = [starts(2:end); height(events) + 1];
moves = zeros(size(trial));
selections = zeros(size(trial));
moves_per_selection = nan(size(trial));
buttonTables = cell(size(trial));
ticksPerSecond = 10000;
recallDuration = 12 * ticksPerSecond;
cursorSteps = [-4 -1 4 1 0];

for i = 1:numel(trial)
    block = events(starts(i)+1:stops(i)-1, :);
    onset = events.tick(starts(i));
    blank = find(block.kind == "Picture" & lower(block.code) == "blank" ...
        & block.tick > onset, 1);
    assert(~isempty(blank), 'Missing recall-ending blank for trial %d.', i);
    ending = block.tick(blank);

    keep = block.kind == "Response" & ismember(block.code, ["1" "2" "3" "4" "5"]) ...
        & block.tick >= onset & block.tick > ending - recallDuration ...
        & block.tick < ending;
    tick = block.tick(keep);
    button = str2double(block.code(keep));
    isSelection = button == 5;
    cursor_position = mod(cumsum(reshape(cursorSteps(button), [], 1)), 16) + 1;
    chosen = reshape(cursor_position(isSelection), 1, []);
    assert(isequal(chosen, performance(i).response), ...
        'Button events do not reproduce the saved selections for trial %d.', i);

    moves(i) = nnz(~isSelection);
    selections(i) = nnz(isSelection);
    if selections(i) > 0
        moves_per_selection(i) = moves(i) / selections(i);
    end

    time_since_first_press_s = zeros(size(tick));
    if ~isempty(tick)
        time_since_first_press_s = (tick - tick(1)) / ticksPerSecond;
    end
    through_final_select = (1:numel(button)).' <= max([0; find(isSelection)]);
    buttonTables{i} = table(repmat(i, numel(button), 1), ...
        repmat(condition(i), numel(button), 1), button, cursor_position, ...
        time_since_first_press_s, through_final_select, ...
        'VariableNames', {'trial','condition','button','cursor_position', ...
        'time_since_first_press_s','through_final_select'});
end

trials = table(trial, condition, moves, selections, moves_per_selection);
buttons = vertcat(buttonTables{:});
end

function fig = plotResponseWindow(buttons, conditions, nTrials)
fig = figure('Name', 'Figure 1d', 'Color', 'white', 'Position', [100 100 740 400]);
ax = axes('Parent', fig);
hold(ax, 'on');
grid(ax, 'on');
box(ax, 'on');

colors = [0.40 0.40 0.40; 0.10 0.45 0.73; 0.77 0.28 0.23];
shown = buttons(buttons.through_final_select, :);
movementKeys = gobjects(numel(conditions), 1);
for i = 1:numel(conditions)
    inCondition = shown.condition == conditions(i);
    movement = inCondition & shown.button ~= 5;
    selection = inCondition & shown.button == 5;
    movementKeys(i) = scatter(ax, shown.time_since_first_press_s(movement), ...
        shown.trial(movement), 10, colors(i, :), 'filled');
    scatter(ax, shown.time_since_first_press_s(selection), shown.trial(selection), ...
        24, colors(i, :), 'o', 'LineWidth', 0.9);
end
selectionKey = scatter(ax, NaN, NaN, 24, colors(1, :), 'o', 'LineWidth', 0.9);
legend(ax, [movementKeys; selectionKey], ...
    {'Control moves','WM3 moves','WM5 moves','Selections'}, 'Location', 'northeast');
ylim(ax, [0, nTrials + 2]);
xlim(ax, [0, max([1; shown.time_since_first_press_s]) + 0.55]);
xlabel(ax, 'Time since first press (s)');
ylabel(ax, 'Trial');
title(ax, 'Example session: Response-window button presses');
end

function fig = plotNavigationEfficiency(trials, conditions)
fig = figure('Name', 'Figure 1e', 'Color', 'white', 'Position', [150 120 620 400]);
ax = axes('Parent', fig);
hold(ax, 'on');
grid(ax, 'on');
box(ax, 'on');

colors = [0.24 0.60 0.77; 0.15 0.45 0.75; 0.78 0.31 0.24];
available = isfinite(trials.moves_per_selection);
yMax = max([1; trials.moves_per_selection(available)]);
padding = 0.04 * yMax;
for i = 1:numel(conditions)
    values = trials.moves_per_selection(available & trials.condition == conditions(i));
    if isempty(values)
        continue
    end
    boxchart(ax, repmat(i, size(values)), values, 'BoxWidth', 0.55, ...
        'BoxFaceColor', colors(i, :));
    text(ax, i, max(values) + padding, sprintf('n=%d', numel(values)), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
end
xlim(ax, [0.5, numel(conditions) + 0.5]);
ylim(ax, [0, yMax + 3*padding]);
xticks(ax, 1:numel(conditions));
xticklabels(ax, conditions);
ylabel(ax, 'Moves per select');
title(ax, 'Example session: Navigation efficiency');
end

function records = readPerformanceLog(path, run)
% Parse complete Target, Response and Time records in their original order.
lines = splitLogLines(path);
titlePattern = '^\s*Olesen[ \t]+Working[ \t]+Memory[ \t]+Task[ \t]*[123]?[ \t]*$';
titles = lines(~cellfun(@(line) isempty(regexpi(line, titlePattern, 'once')), lines));
assert(numel(titles) == 1, 'Expected exactly one Olesen run title.');
runText = regexp(strtrim(titles{1}), '[123]$', 'match', 'once');
namedRun = 1;
if ~isempty(runText)
    namedRun = str2double(runText);
end
assert(namedRun == run, 'The performance-log title indicates run %d.', namedRun);

records = struct('condition', {}, 'response', {});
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
            target = gridPositions(value, false);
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
            response = gridPositions(value, true);
            responded = true;
        case "time"
            assert(active && responded && ~isempty(regexp(value, '^\d+$', 'once')), ...
                'Invalid Time or missing Response.');
            records(end+1) = struct('condition', condition, 'response', response); %#ok<AGROW>
            active = false;
        otherwise
            assert(~active && isempty(records), 'Unrecognized line after trials began.');
    end
end
assert(~active && ~isempty(records), 'Expected a nonempty run with complete trials.');
end

function positions = gridPositions(text, emptyAllowed)
if isempty(text)
    assert(emptyAllowed, 'Missing target sequence.');
    positions = zeros(1, 0);
    return
end
assert(~isempty(regexp(text, '^\d+(\s+\d+)*$', 'once')), 'Invalid grid sequence.');
positions = sscanf(text, '%d').';
assert(all(positions >= 1 & positions <= 16), 'Expected grid positions from 1 to 16.');
end

function events = readPresentationLog(path)
% Presentation's event time is stored in 0.1 ms ticks in column five.
lines = splitLogLines(path);
kind = strings(numel(lines), 1);
code = strings(numel(lines), 1);
tick = zeros(numel(lines), 1);
n = 0;
for i = 1:numel(lines)
    fields = strsplit(lines{i}, sprintf('\t'), 'CollapseDelimiters', false);
    if numel(fields) < 5 || ~ismember(string(fields{3}), ["Manual" "Picture" "Response"])
        continue
    end
    if isempty(regexp(fields{5}, '^\d+$', 'once'))
        continue
    end
    n = n + 1;
    kind(n) = string(fields{3});
    code(n) = string(fields{4});
    tick(n) = str2double(fields{5});
end
events = table(tick(1:n), kind(1:n), code(1:n), ...
    'VariableNames', {'tick','kind','code'});
assert(n > 0 && all(isfinite(events.tick)) && all(diff(events.tick) >= 0), ...
    'Expected a Presentation event log with nondecreasing event times.');
end

function lines = splitLogLines(path)
raw = fileread(path);
if startsWith(raw, char(65279))
    raw = raw(2:end);
end
lines = regexp(raw, '\r\n|\n|\r', 'split');
end
