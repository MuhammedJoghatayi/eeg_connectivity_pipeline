function figureFile = render_eegmmidb_results(resultDir)
%RENDER_EEGMMIDB_RESULTS Plot the paired EEGMMIDB results from public CSVs.
%   With no argument, read and write in docs/results/eegmmidb.

if nargin < 1 || isempty(resultDir)
    here = fileparts(mfilename('fullpath'));
    resultDir = fullfile(here, '..', '..', 'docs', 'results', 'eegmmidb');
end
endpoint = readtable(fullfile(resultDir, 'eegmmidb_primary_endpoint.csv'), 'TextType', 'string');
matched = readtable(fullfile(resultDir, 'matched_epochs.csv'), 'TextType', 'string');
spectral = readtable(fullfile(resultDir, 'vigilance_condition_means.csv'), 'TextType', 'string');

endpoint = sortrows(endpoint, 'recording');
matched = sortrows(matched, 'recording');
open = sortrows(spectral(spectral.conditionLabel == "EyesOpen_Rest", :), 'recording');
closed = sortrows(spectral(spectral.conditionLabel == "EyesClosed_Rest", :), 'recording');
ids = endpoint.recording;
assert(~isempty(ids) && ~any(ismissing(ids)) && numel(unique(ids)) == numel(ids) ...
    && isequal(ids, matched.recording, open.recording, closed.recording), ...
    'Each table must contain one row per included recording in each condition.');

alpha = [open.posterior_alpha_relative closed.posterior_alpha_relative];
dwpli = [endpoint.dwpli_open endpoint.dwpli_closed];
original = endpoint.dwpli_diff;
resampled = matched.matchedDifference;
assert(all(isfinite([alpha dwpli original resampled]), 'all') ...
    && all(abs(original - matched.originalDifference) < 1e-8) ...
    && all(abs(original - diff(dwpli, 1, 2)) < 1e-8), ...
    'The plot requires finite paired values and consistent original differences.');

blue = [0.10 0.40 0.68];
orange = [0.85 0.40 0.12];
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [80 80 850 740]);
closer = onCleanup(@() close(fig));
layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
paired_panel(nexttile(layout), alpha, blue, orange, ...
    'A   Posterior relative alpha', 'Fraction of 1-30 Hz power');
paired_panel(nexttile(layout), dwpli, blue, orange, ...
    'B   Mean alpha dWPLI', 'Mean debiased squared wPLI');

ax = nexttile(layout);
hold(ax, 'on');
limits = [min([original; resampled]) max([original; resampled])];
pad = max(diff(limits) * 0.07, eps);
limits = limits + [-pad pad];
plot(ax, limits, limits, '--', 'Color', [0.5 0.5 0.5]);
scatter(ax, original, resampled, 38, blue, 'filled', 'MarkerFaceAlpha', 0.8);
axis(ax, 'square');
xlim(ax, limits);
ylim(ax, limits);
title(ax, 'C   Epoch-count matching');
xlabel(ax, 'Original dWPLI difference');
ylabel(ax, 'Matched dWPLI difference');

ax = nexttile(layout);
hold(ax, 'on');
yline(ax, 0, ':', 'Color', [0.5 0.5 0.5]);
scatter(ax, diff(alpha, 1, 2), original, 38, blue, 'filled', 'MarkerFaceAlpha', 0.8);
axis(ax, 'square');
title(ax, 'D   Spectral and connectivity changes');
xlabel(ax, 'Posterior relative alpha difference');
ylabel(ax, 'Mean alpha dWPLI difference');

set(findall(fig, 'Type', 'axes'), 'FontSize', 11, 'Box', 'off', 'TickDir', 'out');
figureFile = fullfile(resultDir, 'eegmmidb_results.png');
exportgraphics(fig, figureFile, 'Resolution', 180, 'BackgroundColor', 'white');
end

function paired_panel(ax, values, blue, orange, panelTitle, label)
hold(ax, 'on');
% Give both observations from a recording the same small horizontal offset.
offset = linspace(-0.055, 0.055, size(values, 1))';
x = [1 + offset, 2 + offset];
plot(ax, x', values', '-', 'Color', [0.74 0.77 0.80], 'LineWidth', 0.8);
scatter(ax, x(:, 1), values(:, 1), 27, blue, 'filled');
scatter(ax, x(:, 2), values(:, 2), 27, orange, 'filled');
plot(ax, [1 2], mean(values, 1), 'kd', 'MarkerFaceColor', 'k', 'MarkerSize', 7);
set(ax, 'XLim', [0.77 2.23], 'XTick', [1 2], 'XTickLabel', {'Eyes open', 'Eyes closed'});
title(ax, panelTitle);
ylabel(ax, label);
end
