function [fig, panels] = plot_figure2(scoresDir, outputDir, planPath)
%PLOT_FIGURE2 Recompute and draw manuscript Figure 2a–d.
%   [fig, panels] = plot_figure2(scoresDir) reads the private MB34 scoring
%   outputs behavior_counts.tsv, participant_latency.tsv and
%   participant_positions.tsv. The original MATLAB scorer is score_runs.m.
%   Put figure2_bootstrap_plan.mat beside this function or pass it as planPath.
%   The MAT file contains random row indices, with no identifiers or scores.
%   Pass a private outputDir to export the figure as a PDF and a 600-dpi PNG.
%   With outputDir omitted or "", the function opens the figure in memory.

arguments
    scoresDir (1,1) string
    outputDir (1,1) string = ""
    planPath (1,1) string = ""
end

if planPath == ""
    planPath = fullfile(fileparts(mfilename('fullpath')), 'figure2_bootstrap_plan.mat');
end
assert(isfile(planPath), 'Place figure2_bootstrap_plan.mat beside plot_figure2.m or pass its path.');
plan = load(planPath);
[panels, pairedWM5, sizes] = summarizePanels(scoresDir, plan);
fig = drawFigure(panels, pairedWM5, sizes);

if outputDir ~= ""
    if ~isfolder(outputDir)
        mkdir(outputDir);
    end
    print(fig, fullfile(outputDir, 'Olesen_Figure_2_four_panels.pdf'), '-dpdf', '-painters');
    print(fig, fullfile(outputDir, 'Olesen_Figure_2_four_panels.png'), '-dpng', '-r600');
end
end

function [panels, pairedWM5, sizes] = summarizePanels(scoresDir, plan)
keys = ["window","subject","group","visit","condition"];
groups = ["ALL","MB"];
conditions = ["Control","WM3","WM5"];
loads = conditions(2:3);

counts = readScores(scoresDir, 'behavior_counts.tsv', keys, ["visit","correct","n"]);
latency = readScores(scoresDir, 'participant_latency.tsv', keys, ...
    ["visit","n","median_first_button_latency_s"]);
positions = readScores(scoresDir, 'participant_positions.tsv', [keys,"position"], ...
    ["visit","position","accuracy_pct"]);

counts = sortrows(counts, cellstr(keys));
latency = sortrows(latency, cellstr(keys));
assert(isequal(counts(:, cellstr(keys)), latency(:, cellstr(keys))) && ...
    isequal(counts.n, latency.n), 'The score and latency tables have different rosters or trial totals.');
assert(all(isfinite(counts.correct) & isfinite(counts.n) & counts.n > 0 & ...
    counts.correct >= 0 & counts.correct <= counts.n & counts.correct == fix(counts.correct) & ...
    counts.n == fix(counts.n)), 'Invalid exact-accuracy counts.');
assert(all(ismember(counts.group, groups) & ismember(counts.condition, conditions)) && ...
    height(unique(counts(:, {'subject','group'}))) == numel(unique(counts.subject)), ...
    'The MB34 score table contains an invalid participant, diagnosis or condition.');

% Six score cells and sixteen serial-position cells per participant.
sizes = [numel(unique(counts.subject(counts.group == "ALL"))), ...
    numel(unique(counts.subject(counts.group == "MB")))];
assert(isequal(sizes, [17 22]) && height(counts) == 6 * sum(sizes) && ...
    height(positions) == 16 * sum(sizes), ...
    'Figure 2 requires the primary MB34 cohort of 17 ALL and 22 MB participants.');
assert(all(isfinite(positions.accuracy_pct) & positions.accuracy_pct >= 0 & ...
    positions.accuracy_pct <= 100), 'Invalid serial-position accuracy.');
counts.accuracy_pct = 100 * counts.correct ./ counts.n;

aRows = cell(4, 6);
cRows = cell(8, 10);
dRows = cell(32, 6);
cRow = 0;
dRow = 0;
pairedWM5 = cell(1, 2);
changeMeans = cell(1, 2);
changeBootstraps = cell(1, 2);
changeKeys = {'b_all17','b_mb22'};
endpointKeys = {'c_n17','c_n22'};

for gi = 1:numel(groups)
    group = groups(gi);
    groupCounts = counts(counts.group == group, :);
    groupLatency = latency(latency.group == group, :);
    groupPositions = positions(positions.group == group, :);

    % The original resampling indices refer to this sorted participant order.
    people = sort(unique(groupCounts.subject));
    n = numel(people);
    accuracy = pairedValues(groupCounts, people, conditions, 'accuracy_pct');
    times = pairedValues(groupLatency, people, loads, 'median_first_button_latency_s');
    wm5 = reshape(accuracy(:, 3, :), n, 2);
    pairedWM5{gi} = wm5;
    wm5Means = mean(wm5, 1);

    % Student t intervals for the two pointwise group means in panel a.
    df = n - 1;
    betaQuantile = betaincinv(0.05, df / 2, 0.5);
    tCritical = sqrt(df * (1 - betaQuantile) / betaQuantile);
    halfWidth = tCritical * std(wm5, 0, 1) / sqrt(n);
    for visit = 1:2
        aRows(2 * (gi - 1) + visit, :) = {group, visit, n, wm5Means(visit), ...
            wm5Means(visit) - halfWidth(visit), wm5Means(visit) + halfWidth(visit)};
    end

    % Participant-level before/after differences and shared bootstrap draws.
    change = accuracy(:, :, 2) - accuracy(:, :, 1);
    changeMeans{gi} = mean(change, 1);
    changeDraws = bootstrapIndices(plan, changeKeys{gi}, n);
    changeBootstraps{gi} = bootstrapMeans(change, changeDraws);
    endpointDraws = bootstrapIndices(plan, endpointKeys{gi}, n);

    for li = 1:numel(loads)
        condition = loads(li);
        for visit = 1:2
            endpoints = [times(:, li, visit), accuracy(:, li + 1, visit)];
            averages = mean(endpoints, 1);
            limits = percentileInterval(bootstrapMeans(endpoints, endpointDraws));
            cRow = cRow + 1;
            cRows(cRow, :) = {group, condition, visit, n, averages(1), ...
                limits(1, 1), limits(2, 1), averages(2), limits(1, 2), limits(2, 2)};
        end

        for position = 1:str2double(extractAfter(condition, "WM"))
            selected = groupPositions(groupPositions.condition == condition & ...
                groupPositions.position == position, :);
            accuracyByPosition = pairedValues(selected, people, condition, 'accuracy_pct');
            for visit = 1:2
                dRow = dRow + 1;
                dRows(dRow, :) = {group, condition, visit, position, n, ...
                    mean(accuracyByPosition(:, 1, visit))};
            end
        end
    end
end

difference = changeMeans{1} - changeMeans{2};
limits = percentileInterval(changeBootstraps{1} - changeBootstraps{2});
panels.a = cell2table(aRows, 'VariableNames', ...
    {'group','visit','n','mean_pct','ci_low_pct','ci_high_pct'});
panels.b = table(conditions.', difference.', limits(1, :).', limits(2, :).', ...
    'VariableNames', {'condition','difference_pp','ci_low_pp','ci_high_pp'});
panels.c = cell2table(cRows, 'VariableNames', ...
    {'group','condition','visit','n','mean_latency_s','ci_low_s','ci_high_s', ...
    'mean_pct','ci_low_pct','ci_high_pct'});
panels.d = cell2table(dRows, 'VariableNames', ...
    {'group','condition','visit','position','n','mean_pct'});
panels.a.group = string(panels.a.group);
panels.c.group = string(panels.c.group);
panels.c.condition = string(panels.c.condition);
panels.d.group = string(panels.d.group);
panels.d.condition = string(panels.d.condition);
end

function T = readScores(directory, filename, keys, numericVariables)
path = fullfile(directory, filename);
assert(isfile(path), 'Missing scoring output: %s', filename);
opts = detectImportOptions(path, 'FileType', 'text', 'Delimiter', '\t', ...
    'TextType', 'string', 'VariableNamingRule', 'preserve');
available = string(opts.VariableNames);
assert(all(ismember([keys,numericVariables], available)), ...
    'A required column is missing from %s.', filename);
opts = setvartype(opts, opts.VariableNames, 'string');
T = readtable(path, opts);
T = T(T.window == "MB34", :);
for name = numericVariables
    T.(name) = str2double(T.(name));
end
assert(~isempty(T) && all(~ismissing(T.subject) & strlength(T.subject) > 0) && ...
    all(ismember(T.visit, [1 2])) && height(unique(T(:, cellstr(keys)))) == height(T), ...
    'Missing, invalid, or duplicate MB34 observations in %s.', filename);
end

function X = pairedValues(T, people, conditions, field)
X = nan(numel(people), numel(conditions), 2);
for ci = 1:numel(conditions)
    for visit = 1:2
        selected = T(T.condition == conditions(ci) & T.visit == visit, :);
        [present, order] = ismember(people, selected.subject);
        assert(all(present) && height(selected) == numel(people), ...
            'The paired participant roster is incomplete for %s, visit %d.', conditions(ci), visit);
        X(:, ci, visit) = selected.(field)(order);
    end
end
assert(all(isfinite(X(:))), 'Missing or nonfinite values for %s.', field);
end

function draws = bootstrapIndices(plan, field, n)
assert(isfield(plan, field), 'Missing bootstrap matrix %s.', field);
draws = plan.(field);
assert(isequal(size(draws), [50000 n]) && all(draws(:) >= 1 & draws(:) <= n & ...
    draws(:) == fix(draws(:))), 'Invalid one-based bootstrap indices in %s.', field);
end

function means = bootstrapMeans(values, draws)
means = zeros(size(draws, 1), size(values, 2));
for k = 1:size(values, 2)
    vector = values(:, k);
    means(:, k) = mean(vector(draws), 2);
end
end

function limits = percentileInterval(values)
% Linear interpolation at the same ranks as NumPy's percentile default.
ordered = sort(values, 1);
ranks = 1 + (size(ordered, 1) - 1) * [0.025; 0.975];
lo = floor(ranks);
hi = ceil(ranks);
limits = ordered(lo, :) + (ranks - lo) .* (ordered(hi, :) - ordered(lo, :));
end

function fig = drawFigure(panels, pairedWM5, sizes)
groups = ["ALL","MB"];
loads = ["WM3","WM5"];
groupColors = [32 87 118; 87 87 87] / 255;
loadColors = [97 91 160; 171 72 44] / 255;
font = 'Arial';
if any(strcmpi(listfonts, 'DejaVu Sans'))
    font = 'DejaVu Sans';
end

fig = figure('Name', 'Spatial recall accuracy and response initiation', ...
    'Color', 'white', 'Units', 'inches', 'Position', [1 1 7.4 8.6], ...
    'PaperUnits', 'inches', 'PaperSize', [7.4 8.6], ...
    'PaperPosition', [0 0 7.4 8.6], 'InvertHardcopy', 'off');
a = panelAxes(fig, [0.105 0.715 0.345 0.197], font);
b = panelAxes(fig, [0.620 0.715 0.340 0.197], font);
c = [panelAxes(fig, [0.105 0.405 0.330 0.184], font), ...
    panelAxes(fig, [0.615 0.405 0.330 0.184], font)];
d = [panelAxes(fig, [0.105 0.082 0.330 0.183], font), ...
    panelAxes(fig, [0.615 0.082 0.330 0.183], font)];

panelHeading(fig, 0.035, 0.944, 'a', 'Five-location recall', font);
panelHeading(fig, 0.532, 0.944, 'b', 'Group difference in change', font);
panelHeading(fig, 0.035, 0.640, 'c', 'Response initiation and recall accuracy', font);
panelHeading(fig, 0.035, 0.315, 'd', 'Recall accuracy by serial position', font);
plotPairedAccuracy(a, panels.a, pairedWM5, groups, sizes, groupColors);
plotGroupChange(b, panels.b, loadColors(2, :));
plotResponseAndAccuracy(c, panels.c, groups, sizes, loads, loadColors, font);
plotSerialPosition(d, panels.d, groups, sizes, loads, loadColors);
end

function plotPairedAccuracy(ax, summary, values, groups, sizes, colors)
for gi = 1:numel(groups)
    x = [0 0.83] + (gi - 1) * 2.08;
    offsets = linspace(-0.085, 0.085, sizes(gi));
    color = colors(gi, :);
    pale = 0.29 * color + 0.71;
    for j = 1:sizes(gi)
        plot(ax, x + offsets(j), values{gi}(j, :), '-o', 'Color', pale, ...
            'MarkerFaceColor', pale, 'MarkerSize', 1.8, 'LineWidth', 0.55);
    end
    rows = sortrows(summary(summary.group == groups(gi), :), 'visit');
    errorbar(ax, x.', rows.mean_pct, rows.mean_pct - rows.ci_low_pct, ...
        rows.ci_high_pct - rows.mean_pct, '-o', 'LineWidth', 1.55, ...
        'Color', color, 'MarkerFaceColor', color, 'MarkerSize', 4.3, 'CapSize', 4);
    text(ax, mean(x), -24, sprintf('%s (n = %d)', groups(gi), sizes(gi)), ...
        'HorizontalAlignment', 'center', 'Color', color, 'FontWeight', 'bold', ...
        'FontSize', 8, 'Clipping', 'off');
end
set(ax, 'XLim', [-0.28 3.20], 'YLim', [-3 103], 'YTick', 0:25:100, ...
    'XTick', [0 0.83 2.08 2.91], 'XTickLabel', {'Before','After','Before','After'}, ...
    'YGrid', 'on');
ylabel(ax, 'Exact sequence accuracy (%)');
end

function plotGroupChange(ax, summary, highlight)
line(ax, [0 0], [-0.43 2.65], 'LineStyle', '--', 'Color', [0.56 0.56 0.56], 'LineWidth', 0.75);
for j = 1:height(summary)
    y = 3 - j;
    color = [0.16 0.16 0.16];
    if summary.condition(j) == "WM5"
        color = highlight;
    end
    lo = summary.ci_low_pp(j);
    hi = summary.ci_high_pp(j);
    mid = summary.difference_pp(j);
    plot(ax, [lo hi], [y y], '-', 'Color', color, 'LineWidth', 1.25);
    line(ax, [lo lo NaN hi hi], [y-0.05 y+0.05 NaN y-0.05 y+0.05], 'Color', color);
    plot(ax, mid, y, 'o', 'Color', color, 'MarkerFaceColor', color, 'MarkerSize', 4.4);
    text(ax, mid, y + 0.14, sprintf('%+.1f', mid), 'Color', color, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 8);
end
set(ax, 'XLim', [-30 45], 'YLim', [-0.43 2.65], 'YTick', 0:2, ...
    'YTickLabel', {'WM5','WM3','Visible cues'}, 'XTick', [-20 0 20 40]);
xlabel(ax, 'ALL minus MB change (percentage points)');
end

function plotResponseAndAccuracy(axesList, summary, groups, sizes, loads, colors, font)
for gi = 1:numel(groups)
    ax = axesList(gi);
    groupAxis(ax, groups(gi), sizes(gi));
    set(ax, 'XLim', [0.65 1.82], 'XTick', 0.8:0.2:1.8);
    for li = 1:numel(loads)
        color = colors(li, :);
        pale = 0.38 * color + 0.62;
        rows = sortrows(summary(summary.group == groups(gi) & ...
            summary.condition == loads(li), :), 'visit');
        x = rows.mean_latency_s;
        y = rows.mean_pct;
        for visit = 1:2
            line(ax, [rows.ci_low_s(visit) rows.ci_high_s(visit)], [y(visit) y(visit)], ...
                'Color', pale, 'LineWidth', 0.9);
            line(ax, [x(visit) x(visit)], [rows.ci_low_pct(visit) rows.ci_high_pct(visit)], ...
                'Color', pale, 'LineWidth', 0.9);
        end
        plotVisitArrow(ax, x, y, color);
        plot(ax, x(1), y(1), 'o', 'Color', color, 'MarkerFaceColor', 'white', ...
            'MarkerSize', 5, 'LineWidth', 1.25);
        plot(ax, x(2), y(2), 'o', 'Color', color, 'MarkerFaceColor', color, ...
            'MarkerSize', 4, 'LineWidth', 1.25);
    end
    xlabel(ax, 'Time to first button press (s)');
end
ylabel(axesList(1), 'Exact sequence accuracy (%)');

ax = axesList(2);
handles = gobjects(1, 4);
for li = 1:numel(loads)
    handles(li) = plot(ax, nan, nan, '-', 'Color', colors(li, :), 'LineWidth', 2);
end
ink = [0.12 0.12 0.12];
handles(3) = plot(ax, nan, nan, 'o', 'MarkerFaceColor', 'white', 'Color', ink, 'MarkerSize', 4);
handles(4) = plot(ax, nan, nan, 'o', 'MarkerFaceColor', ink, 'Color', ink, 'MarkerSize', 4);
key = legend(ax, handles, {'WM3','WM5','Before','After'}, 'Orientation', 'horizontal', ...
    'Box', 'off', 'FontSize', 7.4, 'FontName', font, 'Units', 'normalized');
key.ItemTokenSize = [11 7];
key.Position = [0.59 0.637 0.375 0.025];
end

function plotVisitArrow(ax, x, y, color)
% Size the head in display units because the axes use different data units.
axesPixels = getpixelposition(ax);
scale = axesPixels(3:4) ./ [diff(xlim(ax)), diff(ylim(ax))];
delta = [diff(x), diff(y)] .* scale;
distance = hypot(delta(1), delta(2));
if distance == 0
    return
end
direction = delta / distance;
normal = [-direction(2), direction(1)];
headLength = min(7, 0.4 * distance);
headWidth = 0.48 * headLength;
tip = [x(2), y(2)];
left = tip - (headLength * direction + headWidth * normal) ./ scale;
right = tip - (headLength * direction - headWidth * normal) ./ scale;
line(ax, [x(1) tip(1) NaN left(1) tip(1) right(1)], ...
    [y(1) tip(2) NaN left(2) tip(2) right(2)], 'Color', color, 'LineWidth', 1.45);
end

function plotSerialPosition(axesList, summary, groups, sizes, loads, colors)
for gi = 1:numel(groups)
    ax = axesList(gi);
    groupAxis(ax, groups(gi), sizes(gi));
    for li = 1:numel(loads)
        color = colors(li, :);
        for visit = 1:2
            rows = sortrows(summary(summary.group == groups(gi) & ...
                summary.condition == loads(li) & summary.visit == visit, :), 'position');
            style = '--';
            face = 'white';
            if visit == 2
                style = '-';
                face = color;
            end
            plot(ax, rows.position, rows.mean_pct, 'LineStyle', style, 'Color', color, ...
                'Marker', 'o', 'MarkerSize', 3.65, 'MarkerFaceColor', face, ...
                'MarkerEdgeColor', color, 'LineWidth', 1.35);
        end
    end
    set(ax, 'XLim', [0.82 5.17], 'XTick', 1:5);
    xlabel(ax, 'Position in the target sequence');
end
ylabel(axesList(1), 'Correct at that position (%)');
end

function ax = panelAxes(fig, position, font)
ax = axes('Parent', fig, 'Units', 'normalized', 'Position', position, ...
    'FontName', font, 'FontSize', 8.5, 'LineWidth', 0.65, 'Box', 'off', ...
    'GridColor', [0.78 0.78 0.78], 'GridAlpha', 0.45);
hold(ax, 'on');
end

function groupAxis(ax, group, n)
set(ax, 'YLim', [0 101], 'YTick', 0:25:100, 'YGrid', 'on');
title(ax, sprintf('%s (n = %d)', group, n), 'HorizontalAlignment', 'left', ...
    'Units', 'normalized', 'Position', [0 1.02 0], 'FontSize', 8.7);
end

function panelHeading(fig, x, y, letter, label, font)
annotation(fig, 'textbox', [x y 0.032 0.034], 'String', letter, 'FontSize', 13, ...
    'FontWeight', 'bold', 'FontName', font, 'EdgeColor', 'none', 'Margin', 0, ...
    'VerticalAlignment', 'middle');
annotation(fig, 'textbox', [x+0.03 y 0.48 0.034], 'String', label, 'FontSize', 10.3, ...
    'FontWeight', 'bold', 'FontName', font, 'EdgeColor', 'none', 'Margin', 0, ...
    'VerticalAlignment', 'middle');
end
