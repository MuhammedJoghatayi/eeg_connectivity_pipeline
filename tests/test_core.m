function tests = test_core()
%TEST_CORE Events, QC, contrasts, connectivity and synthetic acceptance.
tests = functiontests(localfunctions);
end

%% Event reconstruction and condition assignment

function cfg = event_config()
% Small config at 100 Hz, so samples and seconds are easy to read in the tests.

cfg = config_example(tempdir);
cfg.verbose = false;
cfg.recording.expectedSrate = 100;
cfg.recording.resampleTo = [];
cfg.design.exposure.minGapSec = 5;
cfg.design.transition.maxGapSec = 5;

end

function rec = event_recording(markers, srate)
% Build a recording whose trigger channel carries the given [sample code]
% markers. The data itself is irrelevant to these two stages.

if nargin < 2
    srate = 100;
end

% Fixtures use explicit phase boundaries up to sample 10000. Keep them
% inside the recording so condition tests reach their intended assertions.
nSamples = max(max(markers(:, 1)) + srate, 10000);
trigger = zeros(1, nSamples);
for k = 1:size(markers, 1)
    idx = markers(k, 1):(markers(k, 1) + 1);
    trigger(idx) = markers(k, 2);
end

rec.id             = 'rec01';
rec.data           = zeros(2, nSamples);
rec.trigger        = trigger;
rec.srate          = srate;
rec.channelLabels  = {'E1', 'E2'};
rec.partBoundaries = [];
rec.partFiles      = {'rec01_part1.mat'};
rec.nSamples       = nSamples;

end

function test_pulse_detection_and_decoding(testCase)
% A stuttering trigger line produces one event, not several, and the code is
% read from the decode window.

srate = 1000;
rec = event_recording([1000 11; 3000 31], srate);

% Widen the first pulse and make the line stutter after it: one event, not
% three.
rec.trigger(1000:1003) = 11;
rec.trigger(1005:1006) = 11;

cfg = event_config();
cfg.recording.expectedSrate = srate;
cfg.events.refractoryMs = 10;
cfg.design.exposure.mode = 'sample';
cfg.design.exposure.sample = 2000;

[events, ~] = extract_events(cfg, rec);

verifyEqual(testCase, height(events), 2);
verifyEqual(testCase, events.sample(1), 1000);
verifyEqual(testCase, events.code', [11 31]);
verifyEqual(testCase, events.kind{1}, 'trialOnset');
verifyEqual(testCase, events.task{1}, 'Task1');
verifyEqual(testCase, events.kind{2}, 'blockStart');

end

function test_unmapped_codes_are_kept_and_reported(testCase)

cfg = event_config();
cfg.design.exposure.mode = 'sample';
cfg.design.exposure.sample = 500;

rec = event_recording([100 31; 200 11; 300 99; 600 32]);
[events, info] = extract_events(cfg, rec);

verifyEqual(testCase, info.nUnmapped, 1);
verifyEqual(testCase, events.kind{3}, 'unmapped');
verifyNotEmpty(testCase, info.findings);

end

function test_second_encoding_is_selected_by_recording(testCase)
% Two trigger encodings coexist; the one naming this recording wins.

cfg = event_config();
cfg.design.exposure.mode = 'sample';
cfg.design.exposure.sample = 500;

alternative = cfg.events.encodings(1);
alternative.name       = 'alternative';
alternative.appliesTo  = {'rec01'};
alternative.trialOnset = struct('code', {61, 62}, 'task', {'Task1', 'Task2'});
alternative.blockStart = struct('code', {71, 72, 73}, ...
                               'block', {'Task1', 'Task2', 'Mixed'}, ...
                               'expectedTask', {'Task1', 'Task2', ''});
alternative.trialOffset = [81 82];
alternative.pause       = 91;
cfg.events.encodings(2) = alternative;

rec = event_recording([100 71; 200 61; 300 62]);
[events, info] = extract_events(cfg, rec);

verifyEqual(testCase, info.encoding, 'alternative');
verifyEqual(testCase, events.kind{1}, 'blockStart');
verifyEqual(testCase, events.task{2}, 'Task1');
verifyEqual(testCase, events.task{3}, 'Task2');

end

function test_exposure_boundary_from_gap(testCase)
% The long pause -> block interval is the boundary; the short one is not.

cfg = event_config();          % minGapSec = 5, srate = 100

markers = [100 31; 200 11; 300 41; 400 32; 500 11; ...
           600 41; 1500 33; 1600 11];
rec = event_recording(markers);

[~, info] = extract_events(cfg, rec);

verifyEqual(testCase, info.exposureBoundarySample, 1500);
verifyEqual(testCase, info.exposureGapSec, 9, 'AbsTol', 1e-9);

end

function test_exposure_boundary_failure_is_an_error(testCase)
% No interval reaches the criterion: the run must stop rather than pick the
% largest gap available.

cfg = event_config();
cfg.design.exposure.minGapSec = 30;   % nothing in the fixture is this long

markers = [100 31; 200 11; 300 41; 400 32; 500 11; 600 41; 900 33];
rec = event_recording(markers);

verifyError(testCase, @() extract_events(cfg, rec), ...
            'extract_events:noExposureBoundary');

end

function test_trials_before_the_first_block_are_invalid(testCase)
% A trial with no block marker before it cannot be assigned, and must not be
% attributed to the first block.

cfg = event_config();
cfg.design.exposure.mode = 'sample';
cfg.design.exposure.sample = 5000;

markers = [100 11; 300 31; 400 11];    % first trial precedes the block marker
rec = event_recording(markers);

[events, info] = extract_events(cfg, rec);
trials = assign_conditions(cfg, rec, events, info);

verifyEqual(testCase, height(trials), 2);
verifyFalse(testCase, trials.valid(1));
verifyEqual(testCase, trials.note{1}, 'before_first_block_marker');
verifyTrue(testCase, trials.valid(2));
verifyEqual(testCase, trials.condition{2}, 'Pre_Exposure_Task1');

end

function test_switch_and_repeat_classification(testCase)
% Inside a mixed block: same task is a repetition, changed task is a switch,
% and the opening trial is left unclassified.

cfg = event_config();
cfg.design.exposure.mode = 'sample';
cfg.design.exposure.sample = 10000;

markers = [100 33; 200 11; 300 11; 400 12];
rec = event_recording(markers);

[events, info] = extract_events(cfg, rec);
trials = assign_conditions(cfg, rec, events, info);

verifyEmpty(testCase, trials.transition{1});
verifyEqual(testCase, trials.note{1}, 'no_predecessor_first_trial');
verifyEqual(testCase, trials.transition{2}, 'NonSwitch');
verifyEqual(testCase, trials.transition{3}, 'Switch');
verifyEqual(testCase, trials.transitionCondition{3}, 'Pre_Exposure_Switch');

end

function test_trial_after_long_pause_is_unclassified(testCase)
% A trial whose predecessor is further away than maxGapSec has no valid
% predecessor, so it gets no switch/repetition label.

cfg = event_config();
cfg.design.exposure.mode = 'sample';
cfg.design.exposure.sample = 10000;
cfg.design.transition.maxGapSec = 2;      % 2 s at 100 Hz = 200 samples

markers = [100 33; 200 11; 300 11; 900 11];
rec = event_recording(markers);

[events, info] = extract_events(cfg, rec);
trials = assign_conditions(cfg, rec, events, info);

verifyEqual(testCase, trials.transition{2}, 'NonSwitch');
verifyEmpty(testCase, trials.transition{3});
verifyEqual(testCase, trials.note{3}, 'predecessor_gap_too_long');

end

function test_foreign_task_invalidates_the_whole_declared_block(testCase)
% Contradictions invalidate earlier and later trials in the same block;
% the following explicitly marked mixed block still has valid transitions.

cfg = event_config();
cfg.design.exposure.mode = 'sample';
cfg.design.exposure.sample = 10000;

markers = [100 31; 200 11; 300 12; 400 11; 500 33; 600 11; 700 12];
rec = event_recording(markers);

[events, info] = extract_events(cfg, rec);
[trials, summary] = assign_conditions(cfg, rec, events, info);

verifyEqual(testCase, trials.block(1:3), repmat({'Task1'}, 3, 1));
verifyFalse(testCase, any(trials.valid(1:3)));
verifyTrue(testCase, all(cellfun(@isempty, trials.condition(1:3))));
verifyTrue(testCase, all(cellfun(@isempty, trials.transitionCondition(1:3))));
for k = 1:3
    verifySubstring(testCase, trials.note{k}, 'inconsistent_block_task_content');
end
verifySubstring(testCase, trials.note{2}, 'task_contradicts_block_marker');
verifyEqual(testCase, summary.nInconsistentBlocks, 1);
verifyEqual(testCase, summary.inconsistentBlockIndices, 1);
verifyEqual(testCase, summary.nInconsistentTrials, 3);
verifyEqual(testCase, summary.nValid, 2);
verifyFalse(testCase, any(strcmp(summary.conditionCounts.condition, 'Pre_Exposure_Task1')));

verifyTrue(testCase, all(trials.valid(4:5)));
verifyEmpty(testCase, trials.transition{4});
verifyEqual(testCase, trials.transition{5}, 'Switch');

end

function test_inconsistency_is_local_to_the_block_interval(testCase)

cfg = event_config();
cfg.design.exposure.mode = 'sample';
cfg.design.exposure.sample = 10000;
cfg.design.transition.blocks = {'Task2', 'Mixed'};

% Two Task2 blocks: only the first contains a contradictory Task1 trial.
rec = event_recording([100 32; 200 12; 300 11; 400 12; 500 32; 600 12; 700 12]);
[events, info] = extract_events(cfg, rec);
[trials, summary] = assign_conditions(cfg, rec, events, info);

verifyEqual(testCase, trials.block, repmat({'Task2'}, 5, 1));
verifyEqual(testCase, trials.valid, [false; false; false; true; true]);
verifyTrue(testCase, all(cellfun(@isempty, trials.transition(1:3))));
verifyEmpty(testCase, trials.transition{4});
verifyEqual(testCase, trials.transition{5}, 'NonSwitch');
verifyEqual(testCase, summary.inconsistentBlockIndices, 1);

end

function test_all_trials_can_be_flagged_without_a_summary_error(testCase)

cfg = event_config();
cfg.design.exposure.mode = 'sample';
cfg.design.exposure.sample = 10000;
cfg.design.transition.enabled = false;
rec = event_recording([100 31; 200 12]);
[events, info] = extract_events(cfg, rec);
[trials, summary] = assign_conditions(cfg, rec, events, info);

verifyFalse(testCase, trials.valid);
verifyEqual(testCase, trials.block{1}, 'Task1');
verifyEmpty(testCase, trials.condition{1});
verifyEqual(testCase, summary.nValid, 0);
verifyEqual(testCase, height(summary.conditionCounts), 0);

end

%% Subject and epoch QC gates

function cfg = qc_config()

cfg = config_example(tempdir);
cfg.verbose = false;
cfg.qc.maxBadChannelFraction         = 0.15;
cfg.qc.minEpochRetention             = 0.70;
cfg.qc.minTrialsPerCondition         = 15;
cfg.qc.maxComponentRejectionFraction = 0.40;
cfg.contrast.condA = 'Pre_Exposure_Switch';
cfg.contrast.condB = 'Post_Exposure_Switch';

end

function counts = qc_counts(nA, nB)

counts = table({'Pre_Exposure_Switch'; 'Post_Exposure_Switch'; 'Pre_Exposure_Mixed'}, ...
               [nA; nB; 40], ...
               'VariableNames', {'condition', 'nEpochs'});

end

function metrics = qc_metrics()

metrics.recording          = 'rec01';
metrics.badChannelFraction = 0.05;
metrics.componentFraction  = 0.20;
metrics.retention          = 0.90;
metrics.conditionCounts    = qc_counts(25, 24);

end

function test_clean_recording_is_included(testCase)

qc = evaluate_subject_qc(qc_config(), qc_metrics());

verifyTrue(testCase, qc.include);
verifyEmpty(testCase, qc.reasons);
verifyEqual(testCase, numel(qc.checked), 4);

end

function test_too_many_bad_channels_excludes(testCase)

metrics = qc_metrics();
metrics.badChannelFraction = 0.25;

qc = evaluate_subject_qc(qc_config(), metrics);

verifyFalse(testCase, qc.include);
verifyNotEmpty(testCase, strfind(strjoin(qc.reasons, ' '), 'bad channels'));

end

function test_low_epoch_retention_excludes(testCase)

metrics = qc_metrics();
metrics.retention = 0.55;

qc = evaluate_subject_qc(qc_config(), metrics);

verifyFalse(testCase, qc.include);
verifyNotEmpty(testCase, strfind(strjoin(qc.reasons, ' '), 'retention'));

end

function test_too_few_trials_in_a_contrast_condition_excludes(testCase)

metrics = qc_metrics();
metrics.conditionCounts = qc_counts(25, 9);   % condB short

qc = evaluate_subject_qc(qc_config(), metrics);

verifyFalse(testCase, qc.include);
verifyNotEmpty(testCase, strfind(strjoin(qc.reasons, ' '), 'Post_Exposure_Switch'));

end

function test_missing_contrast_condition_counts_as_zero(testCase)

metrics = qc_metrics();
metrics.conditionCounts = table({'Pre_Exposure_Mixed'}, 40, ...
                                'VariableNames', {'condition', 'nEpochs'});

qc = evaluate_subject_qc(qc_config(), metrics);

verifyFalse(testCase, qc.include);
verifyEqual(testCase, numel(qc.reasons), 2);   % both contrast conditions absent

end

function test_excessive_component_rejection_excludes(testCase)

metrics = qc_metrics();
metrics.componentFraction = 0.6;

qc = evaluate_subject_qc(qc_config(), metrics);

verifyFalse(testCase, qc.include);
verifyNotEmpty(testCase, strfind(strjoin(qc.reasons, ' '), 'components'));

end

function test_gates_run_only_when_their_input_exists(testCase)
% After preprocessing only the channel metric is known; the other gates must
% not fire on absent data.

metrics.recording          = 'rec01';
metrics.badChannelFraction = 0.05;

qc = evaluate_subject_qc(qc_config(), metrics);

verifyTrue(testCase, qc.include);
verifyEqual(testCase, qc.checked, {'badChannelFraction'});

end

function test_unrelated_condition_shortage_does_not_exclude(testCase)
% A condition the contrast does not use may be short without costing the
% recording its place in this contrast.

metrics = qc_metrics();
metrics.conditionCounts = table({'Pre_Exposure_Switch'; 'Post_Exposure_Switch'; 'Pre_Exposure_Task1'}, ...
                                [25; 24; 3], ...
                                'VariableNames', {'condition', 'nEpochs'});

qc = evaluate_subject_qc(qc_config(), metrics);

verifyTrue(testCase, qc.include);

end

%% Paired group matrices and metadata

function [cfg, subjects] = group_fixture()

cfg = config_example(tempdir);
cfg.verbose = false;
conn.channelLabels = {'E1'; 'E2'};
conn.bandNames = {'alpha', 'beta'};
conn.measures = {'dwpli', 'plv'};
for c = 1:2
    labels = {cfg.contrast.condA, cfg.contrast.condB};
    conn.results(c).label = labels{c};
    conn.results(c).nTrials = 20;
    conn.results(c).skipped = false;
    conn.results(c).dwpli = reshape(1:8, [2 2 2]) + 10 * c;
    conn.results(c).plv = conn.results(c).dwpli / 100;
end
for k = 1:2
    subjects(k).id = sprintf('rec%02d', k);
    subjects(k).qc.include = true;
    subjects(k).qc.reasons = {};
    subjects(k).conn = conn;
end

end

function test_matching_metadata_stacks_both_conditions(testCase)

[cfg, subjects] = group_fixture();
subjects(2).conn.results(2).dwpli = subjects(2).conn.results(2).dwpli + 100;
group = extract_group_contrast(cfg, subjects);

verifyEqual(testCase, group.subjects, {'rec01'; 'rec02'});
verifyEqual(testCase, size(group.A.dwpli), [2 2 2 2]);
verifyEqual(testCase, squeeze(group.A.dwpli(1, :, :, :)), subjects(1).conn.results(1).dwpli);
verifyEqual(testCase, squeeze(group.B.dwpli(2, :, :, :)), subjects(2).conn.results(2).dwpli);

end

function test_channel_order_mismatch_is_refused(testCase)

[cfg, subjects] = group_fixture();
subjects(2).conn.channelLabels = {'E2'; 'E1'};
verifyError(testCase, @() extract_group_contrast(cfg, subjects), ...
            'extract_group_contrast:channelMismatch');

end

function test_same_channel_count_with_different_labels_is_refused(testCase)

[cfg, subjects] = group_fixture();
subjects(2).conn.channelLabels = {'E1'; 'E3'};
verifyError(testCase, @() extract_group_contrast(cfg, subjects), ...
            'extract_group_contrast:channelMismatch');

end

function test_band_order_mismatch_is_refused(testCase)

[cfg, subjects] = group_fixture();
subjects(2).conn.bandNames = {'beta', 'alpha'};
verifyError(testCase, @() extract_group_contrast(cfg, subjects), ...
            'extract_group_contrast:bandMismatch');

end

function test_measure_order_mismatch_is_refused(testCase)

[cfg, subjects] = group_fixture();
subjects(2).conn.measures = {'plv', 'dwpli'};
verifyError(testCase, @() extract_group_contrast(cfg, subjects), ...
            'extract_group_contrast:measureMismatch');

end

function test_wrong_matrix_shape_in_either_condition_is_refused(testCase)

for c = 1:2
    [cfg, subjects] = group_fixture();
    % Same element count, wrong shape: must not be silently reshaped.
    subjects(2).conn.results(c).dwpli = zeros(1, 4, 2);
    verifyError(testCase, @() extract_group_contrast(cfg, subjects), ...
                'extract_group_contrast:matrixSizeMismatch');
end

end

function test_extra_matrix_dimension_is_refused(testCase)

[cfg, subjects] = group_fixture();
subjects(1).conn.results(1).dwpli = zeros(2, 2, 2, 2);
verifyError(testCase, @() extract_group_contrast(cfg, subjects), ...
            'extract_group_contrast:matrixSizeMismatch');

end

function test_missing_measure_matrix_is_refused(testCase)

[cfg, subjects] = group_fixture();
subjects(2).conn.results = rmfield(subjects(2).conn.results, 'plv');
verifyError(testCase, @() extract_group_contrast(cfg, subjects), ...
            'extract_group_contrast:missingMeasure');

end

function test_single_band_matrices_are_accepted(testCase)

[cfg, subjects] = group_fixture();
for k = 1:numel(subjects)
    subjects(k).conn.bandNames = {'alpha'};
    for c = 1:2
        for m = 1:numel(subjects(k).conn.measures)
            name = subjects(k).conn.measures{m};
            subjects(k).conn.results(c).(name) = subjects(k).conn.results(c).(name)(:, :, 1);
        end
    end
end
group = extract_group_contrast(cfg, subjects);
verifyEqual(testCase, size(group.A.dwpli, 4), 1);
verifyEqual(testCase, squeeze(group.B.dwpli(2, :, :, 1)), subjects(2).conn.results(2).dwpli);

end

function test_qc_excluded_recording_is_not_validated_or_stacked(testCase)

[cfg, subjects] = group_fixture();
subjects(2).qc.include = false;
subjects(2).qc.reasons = {'bad channels'};
subjects(2).conn = [];
group = extract_group_contrast(cfg, subjects);
verifyEqual(testCase, group.subjects, {'rec01'});
verifyEqual(testCase, group.excluded.recording, {'rec02'});

end

%% FieldTrip sensor connectivity

function cfg = connectivity_config()

cfg = config_example(tempdir);
cfg.verbose = false;
cfg.connectivity.measures  = {'dwpli', 'plv', 'coh'};
cfg.connectivity.minTrials = 10;
cfg.connectivity.windowSec = [0 1];
cfg.connectivity.bands = struct('name', {'alpha'}, 'range', {[9 11]});

end

function [EEG, labels] = connectivity_dataset(nTrials, lagRadians, srate)
% Four channels, one condition:
%   1  a 10 Hz source
%   2  the same source, no lag        -> PLV high, dWPLI near zero
%   3  the same source, lagged        -> PLV high, dWPLI high
%   4  unrelated noise                -> all measures near zero

if nargin < 3
    srate = 250;
end

nSamples = srate;                       % one second
t = (0:(nSamples - 1)) / srate;
noise = 0.35;

data = zeros(4, nSamples, nTrials);
for k = 1:nTrials
    phase = 2 * pi * rand;
    source = sin(2 * pi * 10 * t + phase);
    data(1, :, k) = source                              + noise * randn(1, nSamples);
    data(2, :, k) = source                              + noise * randn(1, nSamples);
    data(3, :, k) = sin(2 * pi * 10 * t + phase - lagRadians) + noise * randn(1, nSamples);
    data(4, :, k) = sin(2 * pi * 10 * t + 2 * pi * rand)      + noise * randn(1, nSamples);
end

EEG.data   = data;
EEG.srate  = srate;
EEG.times  = t * 1000;                  % EEGLAB convention: milliseconds
EEG.trials = nTrials;
EEG.nbchan = 4;
for c = 1:4
    EEG.chanlocs(c).labels = sprintf('E%d', c);
end

labels.condition  = repmat({'Pre_Exposure_Switch'}, nTrials, 1);
labels.transition = repmat({''}, nTrials, 1);

end

function assume_fieldtrip(testCase)

assumeTrue(testCase, exist('ft_freqanalysis', 'file') == 2 && ...
                     exist('ft_connectivityanalysis', 'file') == 2 && ...
                     exist('ft_selectdata', 'file') == 2, ...
           'FieldTrip is not on the MATLAB path.');

end

function test_shape_and_symmetry(testCase)

assume_fieldtrip(testCase);
rng(11);

cfg = connectivity_config();
[EEG, labels] = connectivity_dataset(30, pi / 2);

conn = compute_connectivity(cfg, EEG, labels);

verifyEqual(testCase, numel(conn.results), 1);
verifyFalse(testCase, conn.results(1).skipped);
verifyEqual(testCase, size(conn.results(1).dwpli, 1), 4);
verifyEqual(testCase, size(conn.results(1).dwpli, 2), 4);
verifyEqual(testCase, size(conn.results(1).dwpli, 3), 1);

matrix = conn.results(1).dwpli(:, :, 1);
verifyEqual(testCase, matrix, matrix', 'AbsTol', 1e-10);
verifyEqual(testCase, diag(matrix), zeros(4, 1), 'AbsTol', 1e-12);

end

function test_dwpli_sees_a_lag_and_ignores_zero_lag(testCase)
% A zero-lag copy doesn't raise dWPLI, but a real lag does.

assume_fieldtrip(testCase);
rng(12);

cfg = connectivity_config();
[EEG, labels] = connectivity_dataset(60, pi / 2);

conn = compute_connectivity(cfg, EEG, labels);
dwpli = conn.results(1).dwpli(:, :, 1);

verifyGreaterThan(testCase, dwpli(1, 3), 0.5);    % lagged pair
verifyLessThan(testCase, abs(dwpli(1, 2)), 0.3);  % zero-lag pair
verifyGreaterThan(testCase, dwpli(1, 3), abs(dwpli(1, 2)));

end

function test_plv_and_coherence_see_both_couplings(testCase)
% PLV and coherence keep zero-lag coupling; that's what makes them
% complementary, not redundant.

assume_fieldtrip(testCase);
rng(13);

cfg = connectivity_config();
[EEG, labels] = connectivity_dataset(60, pi / 2);

conn = compute_connectivity(cfg, EEG, labels);
plv = conn.results(1).plv(:, :, 1);
coh = conn.results(1).coh(:, :, 1);

verifyGreaterThan(testCase, plv(1, 2), 0.6);
verifyGreaterThan(testCase, plv(1, 3), 0.6);
verifyGreaterThan(testCase, coh(1, 2), 0.4);
verifyLessThan(testCase, plv(1, 4), 0.4);         % unrelated channel

end

function test_condition_below_minimum_is_skipped(testCase)

assume_fieldtrip(testCase);
rng(14);

cfg = connectivity_config();
cfg.connectivity.minTrials = 40;
[EEG, labels] = connectivity_dataset(20, pi / 2);

conn = compute_connectivity(cfg, EEG, labels);

verifyTrue(testCase, conn.results(1).skipped);
verifyEmpty(testCase, conn.results(1).dwpli);
verifyNotEmpty(testCase, conn.results(1).reason);

end

function test_unknown_measure_is_refused(testCase)

cfg = connectivity_config();
cfg.connectivity.measures = {'dwpli', 'powcorr'};
[EEG, labels] = connectivity_dataset(20, pi / 2);

verifyError(testCase, @() compute_connectivity(cfg, EEG, labels), ...
            'compute_connectivity:unknownMeasure');

end

function test_continuous_data_is_refused(testCase)

assume_fieldtrip(testCase);

cfg = connectivity_config();
EEG.data  = randn(4, 1000);
EEG.srate = 250;
EEG.times = (0:999) / 250 * 1000;
labels.condition = {'Pre_Exposure_Switch'};

verifyError(testCase, @() compute_connectivity(cfg, EEG, labels), ...
            'compute_connectivity:notEpoched');

end

%% Saved epoch records

function save_record(folder, id, include, reason)
record.id = id;
record.EEG = struct('data', zeros(2, 5, 3), 'srate', 100, 'times', 0:10:40);
record.EEG.chanlocs = struct('labels', {'C3', 'C4'});
record.labels.condition  = {'A'; 'A'; 'B'};
record.labels.transition = {''; ''; ''};
if ~isempty(include)
    record.include = include;
    record.reason  = reason;
end
save(fullfile(folder, [id '.mat']), 'record');
end

function test_epoch_records_round_trip_in_id_order(testCase)
temporary = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
cfg = config_example(temporary.Folder);
epochDir = fullfile(cfg.paths.derivatives, 'epochs');
mkdir(epochDir);
save_record(epochDir, 'rec02', false, 'low retention');
save_record(epochDir, 'rec01', [], '');           % no QC fields: defaults apply

records = load_epoch_records(cfg);

verifyEqual(testCase, {records.id}, {'rec01', 'rec02'});
verifyEqual(testCase, size(records(1).EEG.data), [2 5 3]);
verifyEqual(testCase, records(1).labels.condition, {'A'; 'A'; 'B'});
verifyTrue(testCase, records(1).include);
verifyEqual(testCase, records(1).reason, '');
verifyFalse(testCase, records(2).include);
verifyEqual(testCase, records(2).reason, 'low retention');
end

function test_missing_epochs_are_an_error(testCase)
temporary = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
cfg = config_example(temporary.Folder);
verifyError(testCase, @() load_epoch_records(cfg), 'load_epoch_records:noEpochs');
end

%% Synthetic acceptance control flow (isolated test doubles)

function [dataset, result] = acceptance_fixture()

dataset.recordings = {'good', 'bad'};
dataset.badSubject = 'bad';
dataset.nChannels = 2;
dataset.triggerChannel = 3;
dataset.srate = 100;
dataset.labels = {'L', 'R'};
dataset.coupledLeft = 1;
dataset.coupledRight = 2;
result.qcTable = table({'good'; 'bad'}, [true; false], {''; 'bad channels'}, ...
                       'VariableNames', {'recording', 'included', 'reasons'});
result.group.subjects = {'good'};
result.group.channelLabels = {'L'; 'R'};
result.group.bandNames = {'alpha'};
result.group.A.dwpli = reshape([0 0.2 0.2 0], [1 2 2]);
result.group.B.dwpli = reshape([0 0.6 0.6 0], [1 2 2]);

end

function out = run_acceptance_fixture(testCase, dataset, result)
folder = testCase.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);

% The working folder takes precedence without changing any production code.
names = {'generate_synthetic_dataset', 'run_pipeline', 'setup'};
fields = {'dataset', 'result', 'status'};
for k = 1:numel(names)
    fid = fopen(fullfile(folder.Folder, [names{k} '.m']), 'w');
    closer = onCleanup(@() fclose(fid));
    fprintf(fid, ['function out = %s(varargin)\n' ...
                  'saved = load(fullfile(fileparts(mfilename(''fullpath'')), ''fixture.mat''));\n' ...
                  'out = saved.%s;\nend\n'], names{k}, fields{k});
    clear closer;
end

% MATLAB can keep the real function cached after WorkingFolderFixture
% changes folder. Refresh the path cache and clear the three shadowed
% names, so the first test uses the doubles too.
clear_demo_doubles;
% Clear cached doubles at teardown before the working-folder fixture restores cwd.
testCase.addTeardown(@clear_demo_doubles);

% Confirm the doubles are active before exercising acceptance control flow.
for k = 1:numel(names)
    expected = fullfile(folder.Folder, [names{k} '.m']);
    testCase.assertEqual(which(names{k}), expected, ...
        sprintf('Test double for %s is not first on the MATLAB search path.', names{k}));
end

status = struct('name', 'test double', 'probe', '', 'found', true);
save(fullfile(folder.Folder, 'fixture.mat'), 'dataset', 'result', 'status');
options.makeFigure = false; % these doubles exercise acceptance, not rendering
out = run_demo(folder.Folder, options);
end

function test_both_checks_must_pass(testCase)

[dataset, result] = acceptance_fixture();
out = run_acceptance_fixture(testCase, dataset, result);
verifyTrue(testCase, out.checks.passed);
verifyTrue(testCase, out.checks.qc.excluded);
verifyTrue(testCase, out.checks.effect.recovered);

end

function test_surviving_bad_subject_is_an_error(testCase)

[dataset, result] = acceptance_fixture();
result.qcTable.included(2) = true;
result.qcTable.reasons{2} = '';
verifyError(testCase, @() run_acceptance_fixture(testCase, dataset, result), 'run_demo:acceptanceFailed');

end

function test_absent_bad_subject_is_an_error(testCase)

[dataset, result] = acceptance_fixture();
result.qcTable = result.qcTable(1, :);
verifyError(testCase, @() run_acceptance_fixture(testCase, dataset, result), 'run_demo:acceptanceFailed');

end

function test_exclusion_without_a_reason_is_an_error(testCase)

[dataset, result] = acceptance_fixture();
result.qcTable.reasons{2} = '';
verifyError(testCase, @() run_acceptance_fixture(testCase, dataset, result), 'run_demo:acceptanceFailed');

end

function test_equal_lower_or_nonfinite_post_effect_is_an_error(testCase)

for post = [0.2 0.1 NaN Inf]
    [dataset, result] = acceptance_fixture();
    result.group.B.dwpli = reshape([0 post post 0], [1 2 2]);
    verifyError(testCase, @() run_acceptance_fixture(testCase, dataset, result), 'run_demo:acceptanceFailed');
end

end

function test_no_group_is_an_error(testCase)

[dataset, result] = acceptance_fixture();
result.group.subjects = {};
verifyError(testCase, @() run_acceptance_fixture(testCase, dataset, result), 'run_demo:acceptanceFailed');

end

function test_missing_planted_channel_is_an_error(testCase)

[dataset, result] = acceptance_fixture();
result.group.channelLabels{2} = 'unrelated';
verifyError(testCase, @() run_acceptance_fixture(testCase, dataset, result), 'run_demo:acceptanceFailed');

end

function clear_demo_doubles()
clear generate_synthetic_dataset run_pipeline setup;
rehash;
end

%% Epoch identity and input/output safeguards

function test_epoch_labels_preserve_unclassified_trials(testCase)
% The event at +1.3 s must not fill the empty transition at zero.
conditions = repmat({'Pre_Exposure_Mixed'}, 4, 1);
transitions = {''; 'Pre_Exposure_Switch'; ''; 'Pre_Exposure_Repeat'};
[EEG, info] = epoch_identity_fixture(testCase, [2 3.3 10 11.3], conditions, transitions);
verifyEqual(testCase, EEG.etc.pipeline.epochCondition, conditions);
verifyEqual(testCase, EEG.etc.pipeline.epochTransition, transitions);
verifyEqual(testCase, info.conditionCounts.nEpochs( ...
    strcmp(info.conditionCounts.condition, 'Pre_Exposure_Switch')), 1);
verifyEqual(testCase, info.conditionCounts.nEpochs( ...
    strcmp(info.conditionCounts.condition, 'Pre_Exposure_Repeat')), 1);
end

function test_epoch_labels_ignore_preceding_event(testCase)
% In the second epoch, the earlier event is at -200 ms, not at zero.
conditions = {'condition_A'; 'condition_B'};
transitions = {'switch_A'; 'repeat_B'};
[EEG, ~] = epoch_identity_fixture(testCase, [2 2.2], conditions, transitions);
verifyEqual(testCase, EEG.etc.pipeline.epochCondition, conditions);
verifyEqual(testCase, EEG.etc.pipeline.epochTransition, transitions);
end

function test_baseline_seconds_match_direct_subtraction(testCase)
[cfg, input, trials, onsets] = baseline_fixture(testCase);
cfg.epoch.baselineSec = [-0.4 -0.1];
[EEG, ~] = clean_and_epoch(cfg, input, trials);

% Build the reference from the input samples, not another pop_rmbase call.
expected = baseline_reference_epochs(input, EEG.times, onsets);
baseline = EEG.times >= -400 - 1e-6 & EEG.times <= -100 + 1e-6;
assertGreaterThan(testCase, sum(baseline), 2);
expected = expected - mean(expected(:, baseline, :), 2);
verifyEqual(testCase, double(EEG.data), expected, 'AbsTol', 1e-5);
end

function test_disabled_baseline_preserves_epoched_values(testCase)
[cfg, input, trials, onsets] = baseline_fixture(testCase);
verifyEmpty(testCase, cfg.epoch.baselineSec); % retain the disabled default
[EEG, ~] = clean_and_epoch(cfg, input, trials);
expected = baseline_reference_epochs(input, EEG.times, onsets);
verifyEqual(testCase, double(EEG.data), expected, 'AbsTol', 1e-5);
end

function [cfg, EEG, trials, onsets] = baseline_fixture(testCase)
assumeTrue(testCase, exist('pop_importdata', 'file') == 2 && ...
    exist('pop_epoch', 'file') == 2 && exist('pop_reref', 'file') == 2 && ...
    exist('pop_rmbase', 'file') == 2, ...
    'EEGLAB is required to check baseline values through real epoching.');
cfg = config_example(tempdir);
cfg.verbose = false;
cfg.epoch.amplitudeUv = [];
cfg.epoch.jointProbSD = [];
cfg.epoch.kurtosisSD = [];
srate = 100;
t = (0:800) / srate;
x = t + 0.1 * t.^2;
% Opposite channels have zero channel mean, so average reference preserves x.
EEG = pop_importdata('dataformat', 'array', 'data', [x; -x], ...
    'srate', srate, 'nbchan', 2);
% ICA rereferencing matches channel labels; coordinates are not needed here.
EEG.chanlocs = struct('labels', {'E1', 'E2'});
onsets = [2 5];
EEG.event = struct('type', {}, 'latency', {}, 'condition', {}, 'transitioncondition', {});
for k = 1:numel(onsets)
    EEG.event(k).type = 'A';
    EEG.event(k).latency = onsets(k) * srate + 1;
    EEG.event(k).condition = 'A';
    EEG.event(k).transitioncondition = '';
end
EEG = eeg_checkset(EEG, 'eventconsistency');
EEG.icaweights = eye(2);
EEG.icasphere = eye(2);
EEG.icawinv = eye(2);
EEG.icachansind = 1:2;
EEG.etc.pipeline = struct();
EEG.etc.ic_classification.ICLabel.classes = ...
    {'Brain', 'Muscle', 'Eye', 'Heart', 'Line Noise', 'Channel Noise', 'Other'};
EEG.etc.ic_classification.ICLabel.classifications = repmat([1 0 0 0 0 0 0], 2, 1);
trials = table(true(2, 1), {'A'; 'A'}, 'VariableNames', {'valid', 'condition'});
end

function expected = baseline_reference_epochs(input, timesMs, onsets)
expected = zeros(input.nbchan, numel(timesMs), numel(onsets));
for k = 1:numel(onsets)
    samples = round((onsets(k) + timesMs / 1000) * input.srate) + 1;
    expected(:, :, k) = double(input.data(:, samples));
end
end

function [EEG, info] = epoch_identity_fixture(testCase, onsets, conditions, transitions)
assumeTrue(testCase, exist('pop_importdata', 'file') == 2 && ...
    exist('pop_epoch', 'file') == 2 && exist('pop_reref', 'file') == 2, ...
    'EEGLAB is required to check time-locking labels through real epoching.');
cfg = config_example(tempdir);
cfg.verbose = false;
cfg.epoch.baselineSec = [];
cfg.epoch.amplitudeUv = [];
cfg.epoch.jointProbSD = [];
cfg.epoch.kurtosisSD = [];
srate = 100;
t = (0:ceil((max(onsets) + 3) * srate)) / srate;
data = [sin(2*pi*7*t); cos(2*pi*11*t); sin(2*pi*17*t)];
EEG = pop_importdata('dataformat', 'array', 'data', data, 'srate', srate, 'nbchan', 3);
% ICA rereferencing matches channel labels; coordinates are not needed here.
EEG.chanlocs = struct('labels', {'E1', 'E2', 'E3'});
EEG.event = struct('type', {}, 'latency', {}, 'condition', {}, 'transitioncondition', {});
for k = 1:numel(onsets)
    EEG.event(k).type = conditions{k};
    EEG.event(k).latency = round(onsets(k) * srate) + 1;
    EEG.event(k).condition = conditions{k};
    EEG.event(k).transitioncondition = transitions{k};
end
EEG = eeg_checkset(EEG, 'eventconsistency');
EEG.icaweights = eye(3);
EEG.icasphere = eye(3);
EEG.icawinv = eye(3);
EEG.icachansind = 1:3;
EEG.etc.pipeline = struct();
EEG.etc.ic_classification.ICLabel.classes = ...
    {'Brain', 'Muscle', 'Eye', 'Heart', 'Line Noise', 'Channel Noise', 'Other'};
EEG.etc.ic_classification.ICLabel.classifications = repmat([1 0 0 0 0 0 0], 3, 1);
trials = table(true(numel(onsets), 1), conditions, 'VariableNames', {'valid', 'condition'});
[EEG, info] = clean_and_epoch(cfg, EEG, trials);
end

function test_part_labels_and_numeric_order_are_preserved(testCase)
[cfg, folder] = part_fixture(testCase);
srate = 100;
labels = {'E1', 'E2', 'STATUS'};
for k = [1 10 2]
    data = k * ones(3, 10);
    save(fullfile(folder, sprintf('rec01_part%d.mat', k)), 'data', 'srate', 'labels');
end
rec = load_recording(cfg, 'rec01');
verifyEqual(testCase, rec.channelLabels(:), {'E1'; 'E2'});
verifyEqual(testCase, rec.data(1, :), [ones(1,10), 2*ones(1,10), 10*ones(1,10)]);
verifyEqual(testCase, rec.partBoundaries, [11 21]);
end

function test_part_label_reordering_is_refused(testCase)
[cfg, folder] = part_fixture(testCase);
srate = 100; data = zeros(3, 10); labels = {'E1', 'E2', 'STATUS'};
save(fullfile(folder, 'rec01_part1.mat'), 'data', 'srate', 'labels');
labels = {'E2', 'E1', 'STATUS'};
save(fullfile(folder, 'rec01_part2.mat'), 'data', 'srate', 'labels');
verifyError(testCase, @() load_recording(cfg, 'rec01'), 'load_recording:labelMismatch');
end

function test_partial_and_inconsistent_part_labels_are_refused(testCase)
[cfg, folder] = part_fixture(testCase);
srate = 100; data = zeros(3, 10); labels = {'E1', 'E2'};
save(fullfile(folder, 'rec01_part1.mat'), 'data', 'srate', 'labels');
verifyError(testCase, @() load_recording(cfg, 'rec01'), 'load_recording:labelCountMismatch');
labels = {'E1', 'E2', 'STATUS'};
save(fullfile(folder, 'rec01_part1.mat'), 'data', 'srate', 'labels');
save(fullfile(folder, 'rec01_part2.mat'), 'data', 'srate');
verifyError(testCase, @() load_recording(cfg, 'rec01'), 'load_recording:labelMismatch');
end

function test_unlabeled_parts_remain_supported(testCase)
[cfg, folder] = part_fixture(testCase);
srate = 100; data = zeros(3, 10);
save(fullfile(folder, 'rec01_part1.mat'), 'data', 'srate');
save(fullfile(folder, 'rec01_part2.mat'), 'data', 'srate');
rec = load_recording(cfg, 'rec01');
verifyEqual(testCase, rec.channelLabels(:), {'E1'; 'E2'});
end

function [cfg, folder] = part_fixture(testCase)
f = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
cfg = config_example(f.Folder);
cfg.verbose = false;
cfg.recording.dataChannels = 1:2;
cfg.recording.triggerChannel = 3;
cfg.recording.expectedSrate = 100;
folder = fullfile(cfg.paths.raw, 'rec01');
mkdir(folder);
end

function test_existing_core_output_is_never_silently_reused(testCase)
[cfg, ~] = part_fixture(testCase);
folder = fullfile(cfg.paths.derivatives, 'subjects');
mkdir(folder);
result = struct('sentinel', 123);
file = fullfile(folder, 'rec01.mat');
save(file, 'result');
cfg.connectivity.bands(2).range = [8 12];
verifyError(testCase, @() run_pipeline(cfg), 'run_pipeline:existingOutput');
saved = load(file, 'result');
verifyEqual(testCase, saved.result, result);
end

function test_derivatives_outside_recording_selection_are_refused(testCase)
[cfg, ~] = part_fixture(testCase);
folder = fullfile(cfg.paths.derivatives, 'subjects');
mkdir(folder);
result = struct('sentinel', 123);
save(fullfile(folder, 'rec02.mat'), 'result');
cfg.overwrite = true;
verifyError(testCase, @() run_pipeline(cfg), 'run_pipeline:staleRecording');
end

function test_failed_overwrite_removes_old_group_aggregates(testCase)
[cfg, ~] = part_fixture(testCase); % raw/rec01 exists, with no part files
groupDir = fullfile(cfg.paths.derivatives, 'group');
mkdir(groupDir);
groupFile = fullfile(groupDir, [cfg.contrast.name '.mat']);
qcFile = fullfile(groupDir, 'qc_summary.csv');
otherFile = fullfile(groupDir, 'unrelated.mat');

group = struct('sentinel', 123);
save(groupFile, 'group');
save(otherFile, 'group');
oldQc = table({'old'}, 1, 'VariableNames', {'recording', 'included'});
writetable(oldQc, qcFile);
qcText = fileread(qcFile);

% Aggregate-only leftovers must also be protected without overwrite.
cfg.overwrite = false;
verifyError(testCase, @() run_pipeline(cfg), 'run_pipeline:existingOutput');
kept = load(groupFile, 'group');
verifyEqual(testCase, kept.group, group);
verifyEqual(testCase, fileread(qcFile), qcText);

% Once overwrite is allowed, an early failure must not leave old aggregates.
cfg.overwrite = true;
verifyError(testCase, @() run_pipeline(cfg), 'load_recording:noParts');
verifyFalse(testCase, isfile(groupFile));
verifyFalse(testCase, isfile(qcFile));
verifyTrue(testCase, isfile(otherFile));
kept = load(otherFile, 'group');
verifyEqual(testCase, kept.group, group);
end
%% Estimator-control generator contracts (no toolbox or effect-size threshold)

function test_estimator_control_seed_and_independent_null(testCase)
p = estimator_control_protocol('preflight');
before = rng;
a = make_estimator_control(p, 'no_change', 101);
after = rng;
b = make_estimator_control(p, 'no_change', 101);
c = make_estimator_control(p, 'no_change', 102);
verifyEqual(testCase, before, after);
verifyEqual(testCase, a.EEG.data, b.EEG.data);
verifyFalse(testCase, isequal(a.EEG.data, c.EEG.data));
verifyFalse(testCase, isequal(a.truth(1).signal, a.truth(2).signal));
verifyFalse(testCase, isequal(a.truth(1).noise, a.truth(2).noise));
verifyEqual(testCase, size(a.truth(1).data), size(a.truth(2).data));
end

function test_estimator_control_phase_preserves_power_and_noise(testCase)
p = estimator_control_protocol('preflight');
a = make_estimator_control(p, 'phase_consistency', 103);
verifyEqual(testCase, a.truth(1).noise, a.truth(2).noise);
verifyEqual(testCase, a.truth(1).signal(1,:,:), a.truth(2).signal(1,:,:));
verifyFalse(testCase, isequal(a.truth(1).signal(2,:,:), a.truth(2).signal(2,:,:)));
for c = 1:2
    power = mean(a.truth(c).signal.^2, 2);
    verifyEqual(testCase, power, p.signalVariance*ones(size(power)), 'AbsTol', 1e-12);
end
zA = (a.truth(1).phaseDifference-p.lagRadians)/p.phaseSD;
zB = (a.truth(2).phaseDifference-p.lagRadians)/p.phaseSDConsistent;
verifyEqual(testCase, zA, zB, 'AbsTol', 1e-12);
end

function test_estimator_control_snr_preserves_latent_signals(testCase)
p = estimator_control_protocol('preflight');
a = make_estimator_control(p, 'snr_only', 104);
verifyEqual(testCase, a.truth(1).signal, a.truth(2).signal);
verifyEqual(testCase, a.truth(1).phaseDifference, a.truth(2).phaseDifference);
verifyEqual(testCase, a.truth(1).noise./p.noiseSDSnr(1), ...
                      a.truth(2).noise./p.noiseSDSnr(2), 'AbsTol', 1e-12);
verifyEqual(testCase, a.truth(2).data-a.truth(1).data, ...
                      a.truth(2).noise-a.truth(1).noise, 'AbsTol', 1e-12);
end

function test_estimator_control_shared_input_is_instantaneous(testCase)
p = estimator_control_protocol('preflight');
a = make_estimator_control(p, 'instantaneous_shared', 105);
shared = a.truth(2).signal-sqrt(1-p.sharedVarianceFraction)*a.truth(1).signal;
verifyEqual(testCase, shared(1,:,:), shared(2,:,:), 'AbsTol', 1e-12);
verifyEqual(testCase, a.truth(1).noise, a.truth(2).noise);
verifyFalse(testCase, isequal(a.truth(1).signal(1,:,:), a.truth(1).signal(2,:,:)));
end

function test_estimator_control_trial_subsets_are_prespecified(testCase)
p = estimator_control_protocol('preflight');
a = make_estimator_control(p, 'unequal_trials', 106);
verifyEqual(testCase, {a.truth.label}, {'A20','B80','B20','B40'});
verifyEqual(testCase, a.truth(3).data, a.truth(2).data(:,:,1:20));
verifyEqual(testCase, a.truth(4).data, a.truth(2).data(:,:,1:40));
verifyFalse(testCase, isequal(a.truth(1).data, a.truth(3).data));
verifyEqual(testCase, size(a.EEG.data,3), 160);
verifyEqual(testCase, numel(a.labels.condition), 160);
verifyEqual(testCase, sum(strcmp(a.labels.condition,'A20')), 20);
verifyEqual(testCase, {a.comparisons.name}, {'main','matched20','intermediate40'});
end

%% Demo folder

function test_demo_refuses_a_folder_an_earlier_demo_used(testCase)
% A leftover recording in raw/ would join the next run, so the demo stops
% before generating anything.
folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
mkdir(fullfile(folder.Folder, 'raw', 'rec05'));
verifyError(testCase, @() run_demo(folder.Folder), 'run_demo:existingOutput');
end

%% EEGLAB conversion
function test_eeglab_conversion_round_trip(testCase)
% A synthetic recording passed through an EEGLAB struct must come back the
% same: data, part join, events, exposure boundary and trial labels.
assumeTrue(testCase, exist('bandpass', 'file') == 2, ...
           'The synthetic generator needs the Signal Processing Toolbox.');
folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);

cfgA = conversion_config(fullfile(folder.Folder, 'original'));
dataset = generate_synthetic_dataset(cfgA.paths.raw, ...
    struct('nSubjects', 1, 'nSingleTrials', 8, 'nMixedTrials', 40));
cfgA.recording.dataChannels   = 1:dataset.nChannels;
cfgA.recording.triggerChannel = dataset.triggerChannel;
cfgA.recording.expectedSrate  = dataset.srate;
[recA, eventsA, infoA, trialsA] = decode_recording(cfgA, 'rec01');

% The same recording the way EEGLAB holds it: text event types, a boundary
% at the part join, and one event type the conversion is told to ignore.
EEG.data     = recA.data;
EEG.srate    = recA.srate;
EEG.trials   = 1;
EEG.chanlocs = struct('labels', recA.channelLabels(:)');
EEG.event    = struct('type', arrayfun(@num2str, eventsA.code', 'UniformOutput', false), ...
                      'latency', num2cell(eventsA.sample'));
EEG.event(end + 1) = struct('type', 'boundary', 'latency', recA.partBoundaries(1) - 0.5);
EEG.event(end + 1) = struct('type', 'Impedance', 'latency', eventsA.sample(1) + 1);

cfgB = conversion_config(fullfile(folder.Folder, 'converted'));
info = eeglab_to_parts(cfgB, EEG, 'rec01', struct('ignore', {{'Impedance'}}));
cfgB.recording.dataChannels   = 1:info.nChannels;
cfgB.recording.triggerChannel = info.triggerChannel;
cfgB.recording.expectedSrate  = info.srate;
[recB, eventsB, infoB, trialsB] = decode_recording(cfgB, 'rec01');

verifyEqual(testCase, numel(info.files), 2);
verifyEqual(testCase, recB.data, recA.data);
verifyEqual(testCase, recB.channelLabels, recA.channelLabels);
verifyEqual(testCase, recB.partBoundaries, recA.partBoundaries);
verifyEqual(testCase, eventsB, eventsA);
verifyEqual(testCase, infoB, infoA);
verifyEqual(testCase, trialsB, trialsA);
end

function test_eeglab_conversion_refuses_bad_input(testCase)
folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
cfg = conversion_config(folder.Folder);
EEG.data     = zeros(2, 200);
EEG.srate    = 100;
EEG.trials   = 1;
EEG.chanlocs = struct('labels', {'Cz', 'Pz'});
EEG.event    = struct('type', {'11', 'S 99'}, 'latency', {20, 120});

% 'S 99' is neither numeric text nor in codeMap or ignore
verifyError(testCase, @() eeglab_to_parts(cfg, EEG, 'rec01'), 'eeglab_to_parts:unmappedType');

crowded = EEG;
crowded.event = struct('type', {'11', '12'}, 'latency', {20, 21});
verifyError(testCase, @() eeglab_to_parts(cfg, crowded, 'rec01'), 'eeglab_to_parts:eventsTooClose');

% run_pipeline would never list this folder (folderPattern is 'rec*')
verifyError(testCase, @() eeglab_to_parts(cfg, EEG, 'sub01'), 'eeglab_to_parts:folderPattern');

epoched = EEG;
epoched.data = zeros(2, 100, 2);
epoched.trials = 2;
verifyError(testCase, @() eeglab_to_parts(cfg, epoched, 'rec01'), 'eeglab_to_parts:notContinuous');
verifyFalse(testCase, isfolder(fullfile(cfg.paths.raw, 'rec01')));

% a second conversion into the same folder
options = struct('codeMap', {{'S 99', 99}});
eeglab_to_parts(cfg, EEG, 'rec01', options);
verifyError(testCase, @() eeglab_to_parts(cfg, EEG, 'rec01', options), ...
            'eeglab_to_parts:existingParts');
end

function cfg = conversion_config(projectDir)
cfg = config_example(projectDir);
cfg.verbose = false;
end

function [rec, events, info, trials] = decode_recording(cfg, id)
rec = load_recording(cfg, id);
[events, info] = extract_events(cfg, rec);
trials = assign_conditions(cfg, rec, events, info);
end
