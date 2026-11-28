function out = run_demo(workDir, options)
%RUN_DEMO Generate a synthetic dataset and run the whole pipeline on it.
%
%   out = run_demo()                   % into <repo>/derivatives/demo
%   out = run_demo(workDir)
%   out = run_demo(workDir, options)
%
% End-to-end acceptance check for the core pipeline. It runs
%   synthetic generation -> event reconstruction -> preprocessing ->
%   Picard ICA -> ICLabel cleaning -> epoching -> subject QC ->
%   dWPLI / PLV / coherence -> group contrast
% with no path editing, then checks two things:
%
%   1. a stronger shared, lagged alpha signal gives higher dWPLI, the
%      primary measure;
%   2. the planted bad pseudo-subject is excluded by a QC criterion.
%
% Both checks must pass; otherwise run_demo raises run_demo:acceptanceFailed.
% The relative phase is fixed, so the demo does not separate phase dependence
% from SNR (validation/run_estimator_controls does).
%
% Needs EEGLAB (clean_rawdata, Picard, ICLabel, DIPFIT) and FieldTrip.
%
% workDir must not already hold a demo (files in raw/ or derivatives/):
% delete it or pass another folder.
%
% OPTIONS
%   dataset   forwarded to generate_synthetic_dataset
%   makeFigure  export a QC/connectivity summary from this run (default true)

if nargin < 1 || isempty(workDir)
    workDir = fullfile(fileparts(mfilename('fullpath')), 'derivatives', 'demo');
end
if nargin < 2
    options = struct();
end
if ~isfield(options, 'dataset'), options.dataset = struct(); end
if ~isfield(options, 'makeFigure'), options.makeFigure = true; end

% run_pipeline reads every rec* folder in raw/, so recordings left from an
% earlier demo would quietly join.
for sub = {'raw', 'derivatives'}
    leftover = dir(fullfile(workDir, sub{1}));
    if any(~ismember({leftover.name}, {'.', '..'}))
        error('run_demo:existingOutput', ...
              '%s already holds an earlier demo. Delete it or pass another folder.', workDir);
    end
end

fprintf('== synthetic dataset ==\n');
dataset = generate_synthetic_dataset(fullfile(workDir, 'raw'), options.dataset);
fprintf('   %d pseudo-subjects, %d channels at %g Hz (unusable one: %s)\n', ...
        numel(dataset.recordings), dataset.nChannels, dataset.srate, dataset.badSubject);

% ---- configuration ------------------------------------------------------
cfg = config_example(workDir);
cfg.recording.dataChannels    = 1:dataset.nChannels;
cfg.recording.triggerChannel  = dataset.triggerChannel;
cfg.recording.expectedSrate   = dataset.srate;
cfg.overwrite = true;

status = setup(cfg);
needed = ~[status.found];
if isfield(status, 'required')
    needed = needed & [status.required];   % optional extension toolboxes do not block the demo
end
missing = {status(needed).name};
if ~isempty(missing)
    error('run_demo:missingDependencies', ...
          ['The demo needs the full stack; missing: %s. Install them and ' ...
           'run setup(cfg) again. The pipeline has no fallback path.'], ...
           strjoin(missing, ', '));
end

% ---- run ----------------------------------------------------------------
out.dataset = dataset;
out.result  = run_pipeline(cfg);

% ---- acceptance checks --------------------------------------------------
fprintf('\n== acceptance checks ==\n');
out.checks = struct();
out.checks.qc     = check_exclusion(out.result, dataset);
out.checks.effect = check_injected_effect(cfg, out.result, dataset);
out.checks.passed = out.checks.qc.excluded && ~isempty(out.checks.qc.reason) ...
                    && out.checks.effect.recovered;

if ~out.checks.passed
    failures = {};
    if ~out.checks.qc.excluded || isempty(out.checks.qc.reason)
        failures{end + 1} = 'the intended bad pseudo-subject was not excluded with a reason';
    end
    if ~out.checks.effect.recovered
        failures{end + 1} = 'post-exposure alpha dWPLI did not exceed pre-exposure dWPLI on the planted channel groups';
    end
    error('run_demo:acceptanceFailed', 'Demo acceptance failed: %s.', ...
          strjoin(failures, '; '));
end
fprintf('   acceptance: PASSED (both checks)\n');

out.figureFile = '';
if options.makeFigure
    out.figureFile = save_demo_figure(cfg, out);
    fprintf('   synthetic summary figure: %s\n', out.figureFile);
end

end

% =========================================================================

function target = save_demo_figure(cfg, out)
% Show the actual QC decision and paired planted-edge estimates from this run.

fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1050 430]);
closer = onCleanup(@() close(fig)); %#ok<NASGU>
tiledlayout(fig, 1, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
nexttile;
q = out.result.qcTable;
bars = bar(100 * q.badChannelFraction, 'FaceColor', 'flat');
colors = repmat([0.18 0.45 0.58], height(q), 1);
colors(~q.included, :) = repmat([0.74 0.31 0.22], sum(~q.included), 1);
bars.CData = colors;
hold on;
yline(100 * cfg.qc.maxBadChannelFraction, '--', 'Channel-QC limit');
xticks(1:height(q));
xticklabels(q.recording);
ylabel('Bad channels (%)');
title('QC: excluded recordings in red');
box off;

nexttile;
values = out.checks.effect.perSubject;
plot([1 2], values', '-o', 'Color', [0.65 0.72 0.77], 'LineWidth', 1);
hold on;
plot([1 2], mean(values, 1), '-o', 'Color', [0.10 0.30 0.43], ...
     'LineWidth', 3, 'MarkerFaceColor', [0.10 0.30 0.43]);
xlim([0.75 2.25]);
xticks([1 2]);
xticklabels({'Pre', 'Post'});
ylabel('Mean alpha dWPLI (debiased squared wPLI)');
title('Included recordings; bold line = mean');
box off;
sgtitle('Synthetic: increased shared-signal amplitude at fixed lag; descriptive only');

target = fullfile(cfg.paths.derivatives, 'demo_summary.png');
exportgraphics(fig, target, 'Resolution', 160);

end

% -------------------------------------------------------------------------

function check = check_exclusion(result, dataset)
% The unusable pseudo-subject must be excluded, with a reason.

qcTable = result.qcTable;
row = strcmp(qcTable.recording, dataset.badSubject);

check.recording = dataset.badSubject;
check.found     = any(row);
check.excluded  = check.found && ~qcTable.included(row);
check.reason    = '';
if check.found
    check.reason = qcTable.reasons{row};
end

nIncluded = sum(qcTable.included);
check.nIncluded = nIncluded;

if check.excluded
    fprintf('   QC: %s excluded as intended (%s)\n', check.recording, check.reason);
else
    fprintf('   QC: %s was NOT excluded - the QC gates did not bite\n', check.recording);
end
fprintf('   QC: %d of %d pseudo-subjects included\n', nIncluded, height(qcTable));

end

% -------------------------------------------------------------------------

function check = check_injected_effect(cfg, result, dataset)
% Alpha dWPLI between the two coupled channel groups should be higher in
% condB (after the exposure) than in condA (before it).

group = result.group;

check.recovered = false;
check.pre  = NaN;
check.post = NaN;
check.perSubject = [];

if isempty(group.subjects)
    fprintf('   effect: no recording entered the contrast, nothing to check\n');
    return;
end

bandIdx = find(strcmp(group.bandNames, 'alpha'), 1);
if isempty(bandIdx)
    fprintf('   effect: no alpha band in the configuration, nothing to check\n');
    return;
end

leftLabels  = dataset.labels(dataset.coupledLeft);
rightLabels = dataset.labels(dataset.coupledRight);
leftIdx  = find(ismember(group.channelLabels, leftLabels));
rightIdx = find(ismember(group.channelLabels, rightLabels));

if numel(leftIdx) ~= numel(leftLabels) || numel(rightIdx) ~= numel(rightLabels)
    fprintf('   effect: not all planted channel labels are present, nothing to check\n');
    return;
end
if ~isfield(group, 'A') || ~isfield(group, 'B') ...
        || ~isfield(group.A, 'dwpli') || ~isfield(group.B, 'dwpli')
    fprintf('   effect: dWPLI is missing, nothing to check\n');
    return;
end

pre  = group_mean(group.A.dwpli, leftIdx, rightIdx, bandIdx);
post = group_mean(group.B.dwpli, leftIdx, rightIdx, bandIdx);

check.pre       = mean(pre);
check.post      = mean(post);
check.perSubject = [pre, post];
check.recovered = isfinite(check.pre) && isfinite(check.post) && check.post > check.pre;

fprintf('   effect: alpha dWPLI on the coupled pairs, %s = %.3f, %s = %.3f -> %s\n', ...
        cfg.contrast.condA, check.pre, cfg.contrast.condB, check.post, ...
        ternary(check.recovered, 'recovered', 'NOT recovered'));

end

% -------------------------------------------------------------------------

function values = group_mean(block, rowIdx, colIdx, bandIdx)
% Mean connectivity between two channel groups, per recording.

nSubjects = size(block, 1);
values = zeros(nSubjects, 1);
for k = 1:nSubjects
    slice = squeeze(block(k, rowIdx, colIdx, bandIdx));
    values(k) = mean(slice(:));
end

end

% -------------------------------------------------------------------------

function text = ternary(condition, ifTrue, ifFalse)

if condition
    text = ifTrue;
else
    text = ifFalse;
end

end
