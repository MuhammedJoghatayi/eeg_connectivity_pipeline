function out = run_vigilance_analysis(cfg, records)
%RUN_VIGILANCE_ANALYSIS Aggregate EEG vigilance proxies and paired contrasts.
%
%   out = run_vigilance_analysis(cfg)
%   out = run_vigilance_analysis(cfg, records)
%
% Settings come from cfg.vigilance; the minimum epochs per condition, seed,
% overwrite flag and output folder (<derivatives>/vigilance) come from the
% core sections of cfg. Existing outputs need cfg.overwrite = true.
%
% RECORDS defaults to the cleaned epochs saved by run_pipeline
% (load_epoch_records). If given, it is a struct array whose elements contain:
%   .id      recording identifier
%   .EEG     cleaned epoched EEGLAB-like dataset
%   .labels  struct with .condition and optional .transition
%
% Optional fields:
%   .include  logical QC decision (default true)
%   .reason   text explaining exclusion
%
% Tests use within-recording Post-Pre differences and the same two-sided
% sign-flip test as extensions/stats. BH-FDR is reported within each
% contrast and across the full marker panel.

vcfg = cfg.vigilance;
vcfg.minTrialsPerCondition = cfg.connectivity.minTrials;
vcfg.rngSeed   = cfg.rngSeed;
vcfg.outputDir = fullfile(cfg.paths.derivatives, 'vigilance');
vcfg.overwrite = cfg.overwrite;
validate_runner_config(vcfg);
target = fullfile(vcfg.outputDir, 'vigilance_results.mat');
if isfile(target) && ~vcfg.overwrite
    error('run_vigilance_analysis:existingOutput', ...
          ['Output already exists: %s. Use a fresh derivatives directory, or ' ...
           'set cfg.overwrite = true to recompute. Rerun upstream stages first ' ...
           'if inputs or core settings changed.'], target);
end
if nargin < 2 || isempty(records)
    records = load_epoch_records(cfg);
end
check_shared_band_edges(vcfg.bands, cfg.connectivity.bands);
require_function('paired_signflip_test', 'extensions/stats');
require_function('fdr_bh', 'extensions/stats');

if ~isstruct(records) || isempty(records)
    error('run_vigilance_analysis:noRecords', 'records must be a nonempty struct array.');
end

rng(vcfg.rngSeed);
markerNames = marker_list();
expected = expected_directions();

conditionRows = {};
differenceRows = {};
skippedRows = {};
perRecording = struct('id', {}, 'markers', {});

for r = 1:numel(records)
    rec = records(r);
    validate_record(rec, r);
    id = char(rec.id);
    include = true;
    reason = '';
    if isfield(rec, 'include') && ~isempty(rec.include)
        include = logical(rec.include);
    end
    if isfield(rec, 'reason') && ~isempty(rec.reason)
        reason = char(rec.reason);
    end
    if ~include
        skippedRows(end+1, :) = {id, '', 'recording_excluded', reason}; %#ok<AGROW>
        continue;
    end

    m = compute_vigilance_markers(rec.EEG, rec.labels, vcfg);
    perRecording(end+1).id = id; %#ok<AGROW>
    perRecording(end).markers = m;

    for c = 1:numel(vcfg.contrasts)
        contrast = vcfg.contrasts(c);
        preIdx  = label_match(m.epochTable, contrast.pre);
        postIdx = label_match(m.epochTable, contrast.post);
        nPre = sum(preIdx);
        nPost = sum(postIdx);

        if nPre < vcfg.minTrialsPerCondition || nPost < vcfg.minTrialsPerCondition
            msg = sprintf('pre=%d, post=%d, minimum=%d', ...
                nPre, nPost, vcfg.minTrialsPerCondition);
            skippedRows(end+1, :) = {id, contrast.name, 'insufficient_trials', msg}; %#ok<AGROW>
            continue;
        end

        preValues  = aggregate_markers(m.epochTable, preIdx,  markerNames, vcfg.aggregation);
        postValues = aggregate_markers(m.epochTable, postIdx, markerNames, vcfg.aggregation);

        conditionRows(end+1, :) = [{id, contrast.name, 'Pre', contrast.pre, nPre}, num2cell(preValues)]; %#ok<AGROW>
        conditionRows(end+1, :) = [{id, contrast.name, 'Post', contrast.post, nPost}, num2cell(postValues)]; %#ok<AGROW>
        differenceRows(end+1, :) = [{id, contrast.name, nPre, nPost}, num2cell(postValues - preValues)]; %#ok<AGROW>
    end
end

conditionMeans = build_condition_table(conditionRows, markerNames);
subjectDifferences = build_difference_table(differenceRows, markerNames);
skipped = build_skipped_table(skippedRows);
groupTests = build_group_tests(conditionMeans, subjectDifferences, markerNames, expected, vcfg);

out.config = rmfield(vcfg, 'outputDir');
out.matlabVersion = version;
out.conditionMeans = conditionMeans;
out.subjectDifferences = subjectDifferences;
out.groupTests = groupTests;
out.skipped = skipped;
out.perRecording = perRecording;
out.markerNames = markerNames;

if ~isfolder(vcfg.outputDir), mkdir(vcfg.outputDir); end
writetable(conditionMeans, fullfile(vcfg.outputDir, 'vigilance_condition_means.csv'));
writetable(subjectDifferences, fullfile(vcfg.outputDir, 'vigilance_subject_differences.csv'));
writetable(groupTests, fullfile(vcfg.outputDir, 'vigilance_group_tests.csv'));
writetable(skipped, fullfile(vcfg.outputDir, 'vigilance_skipped.csv'));
if height(skipped) > 0
    fprintf('vigilance: %d item(s) skipped; reasons in %s\n', ...
            height(skipped), fullfile(vcfg.outputDir, 'vigilance_skipped.csv'));
end
save(target, 'out');
if cfg.verbose
    fprintf('Wrote vigilance extension outputs to %s\n', vcfg.outputDir);
end

end

% =========================================================================

function check_shared_band_edges(powerBands, connectivityBands)
% A band name used by both analyses must mean the same frequencies in both.
for k = 1:numel(connectivityBands)
    name = connectivityBands(k).name;
    if isfield(powerBands, name) && ~isequal(powerBands.(name), connectivityBands(k).range)
        error('run_vigilance_analysis:bandMismatch', ...
              'cfg.vigilance.bands.%s differs from the %s band in cfg.connectivity.bands.', ...
              name, name);
    end
end
end

function validate_runner_config(vcfg)
required = {'contrasts','minTrialsPerCondition','aggregation','nPermutations','fdrAlpha','rngSeed','outputDir'};
for k = 1:numel(required)
    if ~isfield(vcfg, required{k})
        error('run_vigilance_analysis:badConfig', 'Missing cfg.vigilance.%s.', required{k});
    end
end
if isempty(vcfg.contrasts) || ~all(isfield(vcfg.contrasts, {'name','pre','post'}))
    error('run_vigilance_analysis:badConfig', 'cfg.vigilance.contrasts must contain name, pre and post.');
end
if ~any(strcmpi(vcfg.aggregation, {'mean','median'}))
    error('run_vigilance_analysis:badConfig', 'cfg.vigilance.aggregation must be mean or median.');
end
if vcfg.minTrialsPerCondition < 1 || vcfg.nPermutations < 1
    error('run_vigilance_analysis:badConfig', 'Trial and permutation counts must be positive.');
end
end

function validate_record(rec, idx)
for f = {'id','EEG','labels'}
    if ~isfield(rec, f{1})
        error('run_vigilance_analysis:badRecord', 'records(%d) is missing field %s.', idx, f{1});
    end
end
end

function tf = label_match(T, wanted)
tf = strcmp(T.condition, wanted) | strcmp(T.transition, wanted);
end

function values = aggregate_markers(T, idx, markerNames, method)
values = nan(1, numel(markerNames));
for m = 1:numel(markerNames)
    x = T.(markerNames{m})(idx);
    x = x(isfinite(x));
    if isempty(x), continue; end
    if strcmpi(method, 'median')
        values(m) = median(x);
    else
        values(m) = mean(x);
    end
end
end

function T = build_condition_table(rows, markerNames)
baseNames = {'recording','contrast','state','conditionLabel','nTrials'};
allNames = [baseNames, markerNames];
if isempty(rows)
    T = cell2table(cell(0, numel(allNames)), 'VariableNames', allNames);
else
    T = cell2table(rows, 'VariableNames', allNames);
end
end

function T = build_difference_table(rows, markerNames)
baseNames = {'recording','contrast','nPre','nPost'};
deltaNames = cellfun(@(s) ['delta_' s], markerNames, 'UniformOutput', false);
allNames = [baseNames, deltaNames];
if isempty(rows)
    T = cell2table(cell(0, numel(allNames)), 'VariableNames', allNames);
else
    T = cell2table(rows, 'VariableNames', allNames);
end
end

function T = build_skipped_table(rows)
names = {'recording','contrast','code','reason'};
if isempty(rows)
    T = cell2table(cell(0, numel(names)), 'VariableNames', names);
else
    T = cell2table(rows, 'VariableNames', names);
end
end

function T = build_group_tests(conditionMeans, diffs, markerNames, expected, vcfg)
rows = {};
for c = 1:numel(vcfg.contrasts)
    cname = vcfg.contrasts(c).name;
    dsel = strcmp(diffs.contrast, cname);
    for m = 1:numel(markerNames)
        marker = markerNames{m};
        deltaField = ['delta_' marker];
        d = diffs.(deltaField)(dsel);
        d = d(isfinite(d));
        if numel(d) < 2
            rows(end+1, :) = {cname, marker, numel(d), NaN, NaN, NaN, NaN, NaN, expected.(marker), false}; %#ok<AGROW>
            continue;
        end

        test = paired_signflip_test(d, vcfg.nPermutations);
        preMean  = condition_group_mean(conditionMeans, cname, 'Pre', marker);
        postMean = condition_group_mean(conditionMeans, cname, 'Post', marker);
        directionConsistent = false;
        if expected.(marker) ~= 0 && isfinite(test.mean)
            directionConsistent = sign(test.mean) == expected.(marker);
        end
        rows(end+1, :) = {cname, marker, test.n, preMean, postMean, test.mean, ... %#ok<AGROW>
            test.dz, test.pPermutation, expected.(marker), directionConsistent};
    end
end

names = {'contrast','marker','n','preMean','postMean','deltaMean','cohenDz', ...
         'pPermutation','expectedDirectionReducedVigilance','directionConsistent'};
if isempty(rows)
    T = cell2table(cell(0, numel(names)), 'VariableNames', names);
    T.qWithinContrast = zeros(0,1);
    T.qAcrossPanel = zeros(0,1);
    return;
end
T = cell2table(rows, 'VariableNames', names);

T.qWithinContrast = nan(height(T), 1);
for c = 1:numel(vcfg.contrasts)
    sel = strcmp(T.contrast, vcfg.contrasts(c).name);
    [q, ~] = fdr_bh(T.pPermutation(sel), vcfg.fdrAlpha);
    T.qWithinContrast(sel) = q;
end
[T.qAcrossPanel, ~] = fdr_bh(T.pPermutation, vcfg.fdrAlpha);
end

function mu = condition_group_mean(T, contrast, state, marker)
sel = strcmp(T.contrast, contrast) & strcmp(T.state, state);
x = T.(marker)(sel);
x = x(isfinite(x));
if isempty(x), mu = NaN; else, mu = mean(x); end
end

function names = marker_list()
names = { ...
    'global_delta_relative', ...
    'global_theta_relative', ...
    'global_alpha_relative', ...
    'global_beta_relative', ...
    'global_slow_fast_logratio', ...
    'engagement_logratio', ...
    'frontal_theta_relative', ...
    'frontal_theta_alpha_logratio', ...
    'posterior_alpha_relative'};
end

function s = expected_directions()
s = struct( ...
    'global_delta_relative', 0, ...
    'global_theta_relative', 1, ...
    'global_alpha_relative', 0, ...
    'global_beta_relative', -1, ...
    'global_slow_fast_logratio', 1, ...
    'engagement_logratio', -1, ...
    'frontal_theta_relative', 1, ...
    'frontal_theta_alpha_logratio', 0, ...
    'posterior_alpha_relative', 0);
end

function require_function(name, owner)
if exist(name, 'file') ~= 2 && exist(name, 'builtin') ~= 5
    error('run_vigilance_analysis:missingDependency', ...
          '%s is required from %s but was not found on the MATLAB path.', name, owner);
end
end
