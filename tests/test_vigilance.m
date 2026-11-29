function tests = test_vigilance()
%TEST_VIGILANCE Spectral confound markers, QC and group inference.
tests = functiontests(localfunctions);
end

%% Epoch markers

function test_marker_table_has_expected_shape(testCase)
rng(17);
vcfg = marker_settings();
[EEG, labels] = synthetic_eeg(8, false);
out = compute_vigilance_markers(EEG, labels, vcfg);
verifyEqual(testCase, height(out.epochTable), size(EEG.data, 3));
verifyTrue(testCase, out.regions.frontal.usable);
verifyTrue(testCase, out.regions.posterior.usable);
verifyTrue(testCase, all(isfinite(out.epochTable.global_theta_relative)));
verifyTrue(testCase, all(isfinite(out.epochTable.engagement_logratio)));
end

function test_planted_lower_vigilance_pattern_is_recovered(testCase)
rng(17);
vcfg = marker_settings();
[EEG, labels] = synthetic_eeg(14, false);
out = compute_vigilance_markers(EEG, labels, vcfg);
T = out.epochTable;
pre = strcmp(T.transition, 'Pre_Exposure_Switch');
post = strcmp(T.transition, 'Post_Exposure_Switch');
verifyGreaterThan(testCase, mean(T.frontal_theta_relative(post)), mean(T.frontal_theta_relative(pre)));
verifyGreaterThan(testCase, mean(T.global_slow_fast_logratio(post)), mean(T.global_slow_fast_logratio(pre)));
verifyLessThan(testCase, mean(T.engagement_logratio(post)), mean(T.engagement_logratio(pre)));
end

function test_relative_markers_are_scale_invariant(testCase)
rng(17);
vcfg = marker_settings();
[EEG, labels] = synthetic_eeg(8, false);
outA = compute_vigilance_markers(EEG, labels, vcfg);
EEG.data = EEG.data * 7.25;
outB = compute_vigilance_markers(EEG, labels, vcfg);
fields = {'global_theta_relative','global_slow_fast_logratio','engagement_logratio', ...
          'frontal_theta_relative','posterior_alpha_relative'};
for k = 1:numel(fields)
    verifyEqual(testCase, outA.epochTable.(fields{k}), outB.epochTable.(fields{k}), 'AbsTol', 1e-10);
end
end

function test_missing_regional_labels_do_not_break_global_markers(testCase)
rng(17);
vcfg = marker_settings();
[EEG, labels] = synthetic_eeg(8, true);
out = compute_vigilance_markers(EEG, labels, vcfg);
verifyFalse(testCase, out.regions.frontal.usable);
verifyTrue(testCase, all(isnan(out.epochTable.frontal_theta_relative)));
verifyTrue(testCase, all(isfinite(out.epochTable.global_theta_relative)));
verifyNotEmpty(testCase, out.notes);
end

function vcfg = marker_settings()
cfg = config_example();
vcfg = cfg.vigilance;
end

function [EEG, labels] = synthetic_eeg(nPerCell, dropFrontalLabels)
fs = 200;
duration = 2;
t = 0:(1/fs):(duration - 1/fs);
chanLabels = {'Fz','F3','F4','Cz','O1','O2','Oz','Pz'};
if dropFrontalLabels
    chanLabels(1:3) = {'X1','X2','X3'};
end
nChan = numel(chanLabels);
cellNames = {'Pre_Exposure_Switch','Post_Exposure_Switch', ...
             'Pre_Exposure_NonSwitch','Post_Exposure_NonSwitch'};
nTrials = nPerCell * numel(cellNames);
data = zeros(nChan, numel(t), nTrials);
condition = cell(nTrials,1);
transition = cell(nTrials,1);
idx = 0;
for c = 1:numel(cellNames)
    isPost = startsWith(cellNames{c}, 'Post_');
    for j = 1:nPerCell
        idx = idx + 1;
        transition{idx} = cellNames{c};
        if isPost, condition{idx} = 'Post_Exposure_Mixed'; else, condition{idx} = 'Pre_Exposure_Mixed'; end
        for ch = 1:nChan
            ph = 2*pi*rand(1,3);
            if isPost
                aTheta = 2.6; aAlpha = 1.0; aBeta = 0.7;
            else
                aTheta = 0.8; aAlpha = 1.0; aBeta = 2.3;
            end
            if ch >= 5, aAlpha = aAlpha * 1.6; end
            x = aTheta*sin(2*pi*6*t + ph(1)) + ...
                aAlpha*sin(2*pi*10*t + ph(2)) + ...
                aBeta*sin(2*pi*20*t + ph(3)) + 0.15*randn(size(t));
            data(ch,:,idx) = x;
        end
    end
end
EEG.data = data;
EEG.srate = fs;
EEG.times = t * 1000;
EEG.chanlocs = struct('labels', chanLabels);
labels.condition = condition;
labels.transition = transition;
end

%% Runner and group inference

function test_runner_detects_planted_panel_shift(testCase)
rng(23);
cfg = runner_settings(testCase);
records = make_records(10, 10);
out = run_vigilance_analysis(cfg, records);
T = out.groupTests;
selTheta = strcmp(T.contrast, 'Switch') & strcmp(T.marker, 'frontal_theta_relative');
selEng = strcmp(T.contrast, 'Switch') & strcmp(T.marker, 'engagement_logratio');
verifyEqual(testCase, T.n(selTheta), 10);
verifyGreaterThan(testCase, T.deltaMean(selTheta), 0);
verifyLessThan(testCase, T.pPermutation(selTheta), 0.05);
verifyLessThan(testCase, T.deltaMean(selEng), 0);
verifyLessThan(testCase, T.pPermutation(selEng), 0.05);
verifyTrue(testCase, T.directionConsistent(selTheta));
verifyTrue(testCase, T.directionConsistent(selEng));
end

function test_qc_exclusion_and_trial_minimum_are_recorded(testCase)
rng(23);
cfg = runner_settings(testCase);
records = make_records(5, 10);
records(2).include = false;
records(2).reason = 'synthetic QC exclusion';
% Make record 3 underpowered for Post Switch.
postSwitch = strcmp(records(3).labels.transition, 'Post_Exposure_Switch');
keep = true(numel(postSwitch),1);
postIdx = find(postSwitch);
keep(postIdx(5:end)) = false;
records(3).EEG.data = records(3).EEG.data(:,:,keep);
records(3).labels.condition = records(3).labels.condition(keep);
records(3).labels.transition = records(3).labels.transition(keep);

out = run_vigilance_analysis(cfg, records);
verifyTrue(testCase, any(strcmp(out.skipped.recording, records(2).id) & strcmp(out.skipped.code, 'recording_excluded')));
verifyTrue(testCase, any(strcmp(out.skipped.recording, records(3).id) & strcmp(out.skipped.contrast, 'Switch') & strcmp(out.skipped.code, 'insufficient_trials')));
end

function test_runner_reports_fdr_without_binary_drowsiness_label(testCase)
rng(23);
cfg = runner_settings(testCase);
records = make_records(6, 10);
out = run_vigilance_analysis(cfg, records);
verifyTrue(testCase, ismember('qWithinContrast', out.groupTests.Properties.VariableNames));
verifyTrue(testCase, ismember('qAcrossPanel', out.groupTests.Properties.VariableNames));
verifyFalse(testCase, isfield(out, 'drowsinessConclusion'));
end

function cfg = runner_settings(testCase)
temporary = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
cfg = config_example(temporary.Folder);
cfg.vigilance.nPermutations = 5000;
cfg.connectivity.minTrials = 8;
cfg.verbose = false;
end

function records = make_records(nSubjects, nPerCell)
records = repmat(struct('id','','EEG',[],'labels',[],'include',true,'reason',''), nSubjects, 1);
for s = 1:nSubjects
    [EEG, labels] = synthetic_subject(nPerCell, s);
    records(s).id = sprintf('rec%02d', s);
    records(s).EEG = EEG;
    records(s).labels = labels;
end
end

function [EEG, labels] = synthetic_subject(nPerCell, seed)
rng(100 + seed);
fs = 200;
t = 0:(1/fs):(2 - 1/fs);
chanLabels = {'Fz','F3','F4','Cz','O1','O2','Oz','Pz'};
cellNames = {'Pre_Exposure_Switch','Post_Exposure_Switch', ...
             'Pre_Exposure_NonSwitch','Post_Exposure_NonSwitch'};
nTrials = nPerCell * 4;
data = zeros(numel(chanLabels), numel(t), nTrials);
condition = cell(nTrials,1);
transition = cell(nTrials,1);
idx = 0;
subjectGain = 0.9 + 0.2*rand;
for c = 1:4
    isPost = startsWith(cellNames{c}, 'Post_');
    for j = 1:nPerCell
        idx = idx + 1;
        transition{idx} = cellNames{c};
        if isPost, condition{idx} = 'Post_Exposure_Mixed'; else, condition{idx} = 'Pre_Exposure_Mixed'; end
        for ch = 1:numel(chanLabels)
            ph = 2*pi*rand(1,3);
            if isPost
                theta = 2.4; alpha = 1.0; beta = 0.8;
            else
                theta = 0.9; alpha = 1.0; beta = 2.1;
            end
            if ch >= 5, alpha = 1.6*alpha; end
            data(ch,:,idx) = subjectGain*( ...
                theta*sin(2*pi*6*t + ph(1)) + ...
                alpha*sin(2*pi*10*t + ph(2)) + ...
                beta*sin(2*pi*20*t + ph(3))) + 0.18*randn(size(t));
        end
    end
end
EEG.data = data;
EEG.srate = fs;
EEG.times = t*1000;
EEG.chanlocs = struct('labels', chanLabels);
labels.condition = condition;
labels.transition = transition;
end

function test_existing_output_requires_explicit_overwrite(testCase)
folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
cfg = config_example(folder.Folder);
cfg.verbose = false;
cfg.overwrite = false;
mkdir(fullfile(cfg.paths.derivatives, 'subjects'));
outDir = fullfile(cfg.paths.derivatives, 'vigilance');
if ~isfolder(outDir), mkdir(outDir); end
sentinel = 123;
file = fullfile(outDir, 'vigilance_results.mat');
save(file, 'sentinel');
verifyError(testCase, @() run_vigilance_analysis(cfg), 'run_vigilance_analysis:existingOutput');
saved = load(file, 'sentinel');
verifyEqual(testCase, saved.sentinel, sentinel);
end
