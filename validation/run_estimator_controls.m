function out = run_estimator_controls(outputDir, mode)
%RUN_ESTIMATOR_CONTROLS Synthetic estimator controls through compute_connectivity.
%
%   out = run_estimator_controls(outputDir, 'preflight')   % 3 realizations
%   out = run_estimator_controls(outputDir, 'evaluation')  % fixed 200
%   out = run_estimator_controls(outputDir, 'render')      % saved MAT only
%   An empty outputDir means <repo>/derivatives/estimator_controls_<mode>.
%
% Requires FieldTrip only. The output folder must be new or empty.
% See docs/validation.md for the design and results.

if nargin < 2, mode = 'preflight'; end
mode = validatestring(mode, {'preflight', 'evaluation', 'render'});
repoRoot = fileparts(fileparts(mfilename('fullpath')));
if nargin < 1 || isempty(outputDir)
    outputDir = fullfile(repoRoot, 'derivatives', ['estimator_controls_' mode]);
end
if strcmp(mode, 'render')
    saved = load(fullfile(outputDir, 'estimator_controls.mat'), 'out');
    out = saved.out;
    render_summary(out, outputDir);
    out.metadata.status = 'complete';
    save(fullfile(outputDir, 'estimator_controls.mat'), 'out', '-v7');
    return;
end

addpath(repoRoot, fullfile(repoRoot, 'pipeline'), fullfile(repoRoot, 'synthetic'), ...
        fullfile(repoRoot, 'tests'));
if exist('ft_defaults', 'file') == 2
    evalc('ft_defaults');
end
required = {'ft_selectdata', 'ft_freqanalysis', 'ft_connectivityanalysis'};
for k = 1:numel(required)
    assert(exist(required{k}, 'file') == 2, ...
        'run_estimator_controls:missingDependency', ...
        'Add FieldTrip to the MATLAB path first: missing %s.', required{k});
end
if isfile(outputDir)
    error('run_estimator_controls:existingOutput', 'Output path is a file.');
end
if isfolder(outputDir)
    entries = dir(outputDir);
    if any(~ismember({entries.name}, {'.','..'}))
        error('run_estimator_controls:existingOutput', ...
              'Use a fresh empty output directory; prior results are preserved.');
    end
else
    mkdir(outputDir);
end

p = estimator_control_protocol(mode);
cfg = struct('verbose', false, 'connectivity', p.connectivity);
out.protocol = p;
out.metadata.localRunTime = datestr(now, 30);
out.metadata.matlab = version;
out.metadata.fieldtrip = 'unknown';
if exist('ft_version', 'file') == 2
    out.metadata.fieldtrip = ft_version;
end
out.metadata.status = 'started';

if strcmp(mode, 'preflight')
    suite = matlab.unittest.TestSuite.fromFile(fullfile(repoRoot, 'tests', 'test_core.m'));
    suite = suite(contains({suite.Name}, '/test_estimator_control_'));
    assert(numel(suite) == 5, 'Expected exactly five generator contract tests.');
    runner = matlab.unittest.TestRunner.withTextOutput('OutputDetail', 3);
    checks = runner.run(suite);
    assert(all([checks.Passed]), 'run_estimator_controls:generatorChecks', ...
           'A generator check failed or is incomplete; see the output above.');
end

estimateRows = {}; differenceRows = {}; diagnosticRows = {};
sample = []; scenario = ''; replication = 0; seed = NaN;
started = tic;
try
    for s = 1:numel(p.scenarios)
        scenario = p.scenarios{s};
        for replication = 1:p.nReplications
            seed = p.baseSeed + s*p.seedStride + replication;
            sample = make_estimator_control(p, scenario, seed);
            [~] = evalc('conn = compute_connectivity(cfg, sample.EEG, sample.labels);'); % silence FieldTrip
            [estimates, differences] = collect_estimates(conn, sample, replication, p);
            estimateRows = [estimateRows; estimates]; %#ok<AGROW>
            differenceRows = [differenceRows; differences]; %#ok<AGROW>
            diagnosticRows = [diagnosticRows; model_diagnostics(sample, replication, p)]; %#ok<AGROW>
            values = cellfun(@(x) x.estimate, estimates);
            assert(all(isfinite(values)), 'run_estimator_controls:nonfiniteEstimate', ...
                   'A nonfinite estimate occurred; no realization may be silently dropped.');
            if mod(replication, 25) == 0 || replication == p.nReplications
                fprintf('%s: %d/%d realizations (%.1f min elapsed)\n', ...
                    scenario, replication, p.nReplications, toc(started)/60);
            end
        end
    end
    out.estimates = struct2table(vertcat(estimateRows{:}));
    out.differences = struct2table(vertcat(differenceRows{:}));
    out.diagnostics = struct2table(vertcat(diagnosticRows{:}));
    assert(height(out.estimates) == 36*p.nReplications && ...
           height(out.differences) == 21*p.nReplications && ...
           height(out.diagnostics) == 24*p.nReplications, ...
           'run_estimator_controls:incompleteRows', 'The fixed protocol has missing output rows.');
    out.estimateSummary = summarize_values(out.estimates, ...
        {'scenario','condition','measure','nTrials'}, 'estimate');
    out.differenceSummary = summarize_values(out.differences, ...
        {'scenario','comparison','measure','nTrialsA','nTrialsB'}, 'difference');
catch problem
    % Keep completed rows and the failing input for diagnosis.
    failure = struct('scenario', scenario, 'replication', replication, ...
                     'seed', seed, 'identifier', problem.identifier, 'message', problem.message);
    out.metadata.status = 'incomplete';
    save(fullfile(outputDir, 'estimator_controls_partial.mat'), ...
         'out', 'estimateRows', 'differenceRows', 'diagnosticRows', 'failure', 'sample', '-v7');
    rethrow(problem);
end
out.metadata.elapsedSeconds = toc(started);
out.metadata.status = 'estimates_complete';
save(fullfile(outputDir, 'estimator_controls.mat'), 'out', '-v7');
writetable(out.estimates, fullfile(outputDir, 'estimates.csv'));
writetable(out.differences, fullfile(outputDir, 'differences.csv'));
writetable(out.diagnostics, fullfile(outputDir, 'model_diagnostics.csv'));
writetable(out.estimateSummary, fullfile(outputDir, 'estimate_summary.csv'));
writetable(out.differenceSummary, fullfile(outputDir, 'difference_summary.csv'));
% Results are saved before plotting; mode 'render' redraws from the MAT file.
render_summary(out, outputDir);
out.metadata.status = 'complete';
save(fullfile(outputDir, 'estimator_controls.mat'), 'out', '-v7');
fprintf('Saved %s run to %s. Inspect distributions and model diagnostics.\n', mode, outputDir);
end

function [estimates, differences] = collect_estimates(conn, sample, replication, p)
estimates = {}; differences = {};
for c = 1:numel(sample.truth)
    label = sample.truth(c).label;
    idx = find(strcmp({conn.results.label}, label));
    assert(isscalar(idx) && ~conn.results(idx).skipped, ...
           'run_estimator_controls:missingCondition', 'A required condition was skipped.');
    n = size(sample.truth(c).data, 3);
    assert(conn.results(idx).nTrials == n, 'Estimator trial count differs from generator.');
    for m = 1:numel(p.connectivity.measures)
        measure = p.connectivity.measures{m};
        matrix = conn.results(idx).(measure);
        row = struct('scenario', sample.scenario, 'replication', replication, ...
            'seed', sample.seed, 'condition', label, 'measure', measure, ...
            'nTrials', n, 'estimate', matrix(1, 2, 1));
        estimates{end+1, 1} = row; %#ok<AGROW>
    end
end
for c = 1:numel(sample.comparisons)
    comparison = sample.comparisons(c);
    a = conn.results(strcmp({conn.results.label}, comparison.conditionA));
    b = conn.results(strcmp({conn.results.label}, comparison.conditionB));
    for m = 1:numel(p.connectivity.measures)
        measure = p.connectivity.measures{m};
        A = a.(measure); B = b.(measure);
        row = struct('scenario', sample.scenario, 'replication', replication, ...
            'seed', sample.seed, 'comparison', comparison.name, 'measure', measure, ...
            'conditionA', a.label, 'conditionB', b.label, ...
            'nTrialsA', a.nTrials, 'nTrialsB', b.nTrials, ...
            'estimateA', A(1, 2, 1), 'estimateB', B(1, 2, 1), ...
            'difference', B(1, 2, 1)-A(1, 2, 1));
        differences{end+1, 1} = row; %#ok<AGROW>
    end
end
end

function rows = model_diagnostics(sample, replication, p)
rows = {};
t = sample.EEG.times/1000;
selected = t >= p.connectivity.windowSec(1)-1e-10 & ...
           t <= p.connectivity.windowSec(2)+1e-10;
for c = 1:numel(sample.truth)
    truth = sample.truth(c);
    for channel = 1:2
        fullSignal = reshape(truth.signal(channel, :, :), [], 1);
        signal = reshape(truth.signal(channel, selected, :), [], 1);
        noise = reshape(truth.noise(channel, selected, :), [], 1);
        observed = reshape(truth.data(channel, selected, :), [], 1);
        latentR = NaN;
        if ~isempty(truth.phaseDifference)
            latentR = mean(abs(mean(exp(1i*truth.phaseDifference), 2)));
        end
        row = struct('scenario', sample.scenario, 'replication', replication, ...
            'seed', sample.seed, 'condition', truth.label, 'channel', channel, ...
            'nTrials', size(truth.data, 3), 'nWindowSamples', sum(selected), ...
            'signalPowerFullEpoch', mean(fullSignal.^2), ...
            'signalPowerWindow', mean(signal.^2), 'noisePowerWindow', mean(noise.^2), ...
            'observedPowerWindow', mean(observed.^2), ...
            'realizedBroadbandSnrDb', 10*log10(mean(signal.^2)/mean(noise.^2)), ...
            'latentPhaseResultant', latentR);
        rows{end+1, 1} = row; %#ok<AGROW>
    end
end
end

function summary = summarize_values(T, groupVariables, valueName)
summary = unique(T(:, groupVariables), 'stable'); % table uniqueness is by row
fields = {'nRealizations','mean','median','sd','monteCarloSE', ...
          'meanCiLow','meanCiHigh','percentile2p5','percentile97p5','fractionNegative'};
for j = 1:numel(fields), summary.(fields{j}) = nan(height(summary), 1); end
for g = 1:height(summary)
    selected = true(height(T), 1);
    for j = 1:numel(groupVariables)
        name = groupVariables{j};
        if iscell(T.(name))
            selected = selected & strcmp(T.(name), summary.(name){g});
        else
            selected = selected & T.(name) == summary.(name)(g);
        end
    end
    values = T.(valueName)(selected);
    assert(all(isfinite(values)), 'No nonfinite values may be removed from summaries.');
    n = numel(values); mu = mean(values); sd = std(values, 0); se = sd/sqrt(n);
    q = interp1(1:n, sort(values), 1+(n-1)*[0.025 0.975]);
    summary.nRealizations(g) = n;
    summary.mean(g) = mu; summary.median(g) = median(values); summary.sd(g) = sd;
    summary.monteCarloSE(g) = se;
    summary.meanCiLow(g) = mu-1.96*se; summary.meanCiHigh(g) = mu+1.96*se;
    summary.percentile2p5(g) = q(1); summary.percentile97p5(g) = q(2);
    summary.fractionNegative(g) = mean(values < 0);
end
end

function render_summary(out, outputDir)
p = out.protocol;
T = out.differences(strcmp(out.differences.comparison, 'main'), :);
allValues = [T.estimateA; T.estimateB; T.difference; ...
             out.estimateSummary.meanCiLow; out.estimateSummary.meanCiHigh; ...
             out.differenceSummary.meanCiLow; out.differenceSummary.meanCiHigh];
limits = [min([0; allValues])-0.06, max([0; allValues])+0.06];
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [80 80 1250 1100]);
closer = onCleanup(@() close(fig));  %#ok<NASGU>
layout = tiledlayout(fig, 5, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
modeLabel = upper(p.mode);
if strcmp(p.mode, 'preflight'), modeLabel = 'PREFLIGHT ONLY - NOT SCIENTIFIC EVIDENCE'; end
title(layout, {sprintf('Synthetic estimator controls | %s | R = %d', modeLabel, p.nReplications), ...
    'A and B: absolute estimates; B-A: paired differences. Dots: realizations. Black: mean and approximate 95% Monte Carlo CI.'}, ...
    'FontSize', 12, 'FontWeight', 'normal');
measureTitles = {'dWPLI (squared scale)', 'PLV', 'Coherence (magnitude)'};
colors = [0.10 0.40 0.68; 0.85 0.40 0.12; 0.47 0.28 0.65];
positions = [1 2 4];
for s = 1:numel(p.scenarios)
    for m = 1:3
        ax = nexttile(layout);
        selected = strcmp(T.scenario, p.scenarios{s}) & ...
                   strcmp(T.measure, p.connectivity.measures{m});
        values = [T.estimateA(selected), T.estimateB(selected), T.difference(selected)];
        hold(ax, 'on');
        yline(ax, 0, '--', 'Color', [0.65 0.65 0.65]);
        xline(ax, 2.8, ':', 'Color', [0.7 0.7 0.7]);
        jitter = 0.28*(mod((1:size(values,1))'*0.61803398875, 1)-0.5);
        for j = 1:3
            scatter(ax, positions(j)+jitter, values(:,j), 8, colors(j,:), ...
                    'filled', 'MarkerFaceAlpha', 0.28);
            se = std(values(:,j), 0)/sqrt(size(values,1));
            errorbar(ax, positions(j), mean(values(:,j)), 1.96*se, 'kd', ...
                     'MarkerFaceColor', 'k', 'MarkerSize', 4, 'CapSize', 7);
        end
        set(ax, 'XTick', positions, 'XTickLabel', {'A','B','B-A'}, ...
            'XLim', [0.5 4.5], 'YLim', limits, 'FontSize', 9, 'Box', 'off');
        grid(ax, 'on');
        if s == 1, title(ax, measureTitles{m}, 'FontSize', 11); end
        if m == 1, ylabel(ax, {p.scenarioTitles{s}; 'estimate / difference'}, 'FontSize', 10); end
    end
end
exportgraphics(fig, fullfile(outputDir, 'estimator_controls.png'), 'Resolution', 180);
exportgraphics(fig, fullfile(outputDir, 'estimator_controls.pdf'), 'ContentType', 'vector');
end
