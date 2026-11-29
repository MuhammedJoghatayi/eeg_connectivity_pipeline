function tests = test_demo()
%TEST_DEMO End-to-end synthetic run: core acceptance, saved epochs, and every
% extension on the demo's own derivatives. The demo runs once (setupOnce);
% each extension test then reads what the core wrote.
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
assumeTrue(testCase, exist('pop_importdata', 'file') == 2, 'EEGLAB is not available.');
assumeTrue(testCase, ...
    (exist('clean_artifacts', 'file') == 2) || (exist('clean_rawdata', 'file') == 2), ...
    'The clean_rawdata plugin is not available.');
assumeTrue(testCase, exist('picard', 'file') == 2, 'Picard is not available.');
assumeTrue(testCase, exist('iclabel', 'file') == 2, 'ICLabel is not available.');
assumeTrue(testCase, exist('ft_freqanalysis', 'file') == 2 && ...
                     exist('ft_selectdata', 'file') == 2 && ...
                     exist('ft_connectivityanalysis', 'file') == 2, ...
           'The required FieldTrip functions are not available.');
assumeTrue(testCase, ~isempty(which('dipfit')) || ~isempty(which('pop_dipfit_settings')), ...
           'DIPFIT is required for the demo electrode lookup.');
assumeTrue(testCase, exist('bandpass', 'file') == 2, ...
           'The Signal Processing Toolbox is not available.');

folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);

% A smaller dataset than the shipped demo, so the test stays tolerable, but
% still three usable pseudo-subjects and one that must be excluded.
options.dataset = struct('nSubjects', 4, 'badSubject', 3, ...
                         'nSingleTrials', 8, 'nMixedTrials', 40);
out = run_demo(folder.Folder, options);

cfg = out.result.cfg;
cfg.verbose   = false;
cfg.overwrite = true;

testCase.TestData.out      = out;
testCase.TestData.cfg      = cfg;
testCase.TestData.included = cellstr(out.result.group.subjects(:))';
end

%% Core acceptance

function test_core_acceptance(testCase)
out = testCase.TestData.out;

% every stage produced output
verifyEqual(testCase, numel(out.result.subjects), 4);
for k = 1:numel(out.result.subjects)
    verifyNotEmpty(testCase, out.result.subjects(k).id);
    verifyTrue(testCase, isfield(out.result.subjects(k).qc, 'include'));
end
verifyTrue(testCase, height(out.result.qcTable) == 4);

% group contrast has the expected shape
group = out.result.group;
verifyNotEmpty(testCase, group.subjects);
verifyTrue(testCase, isfield(group.A, 'dwpli'));
nChannels = numel(group.channelLabels);
nBands    = numel(group.bandNames);
verifyEqual(testCase, size(group.A.dwpli), ...
            [numel(group.subjects), nChannels, nChannels, nBands]);
verifyFalse(testCase, all(isnan(group.A.dwpli(:))));

% unusable subject is excluded with a reason
verifyTrue(testCase, out.checks.qc.excluded, ...
           'The deliberately unusable pseudo-subject was not excluded.');
verifyNotEmpty(testCase, out.checks.qc.reason);
verifyFalse(testCase, ismember(out.dataset.badSubject, out.result.group.subjects));

% channel failure is saved before cleaning/epoching or connectivity
saved = load(fullfile(out.result.cfg.paths.derivatives, 'subjects', ...
                      [out.dataset.badSubject '.mat']), 'result');
verifyEqual(testCase, saved.result.qc.checked, {'badChannelFraction'});
verifyEmpty(testCase, saved.result.epochInfo);
verifyEmpty(testCase, saved.result.conn);
verifyFalse(testCase, isfield(saved.result.qc.metrics, 'retention'));

% bad subject's flat channels exceed the QC limit
id = out.dataset.badSubject;
for p = 1:2
    raw = load(fullfile(out.result.cfg.paths.raw, id, ...
                        sprintf('%s_part%d.mat', id, p)), 'data');
    flat = all(raw.data(1:out.dataset.nChannels, :) == 0, 2);
    verifyGreaterThanOrEqual(testCase, sum(flat), 6);
    verifyGreaterThan(testCase, sum(flat) / out.dataset.nChannels, ...
                      out.result.cfg.qc.maxBadChannelFraction);
end

% injected coupling is recovered in dWPLI
verifyTrue(testCase, out.checks.effect.recovered, ...
           'The injected alpha coupling increase was not recovered in dWPLI.');
verifyGreaterThan(testCase, out.checks.effect.post, out.checks.effect.pre);
verifyTrue(testCase, out.checks.passed);
verifyTrue(testCase, isfile(out.figureFile));
imageInfo = imfinfo(out.figureFile);
verifyGreaterThan(testCase, imageInfo.Width, 500);
verifyGreaterThan(testCase, imageInfo.Height, 200);
verifyEqual(testCase, saved.result.config, rmfield(out.result.cfg, 'paths'));
end

function test_saved_epochs_match_qc(testCase)
out = testCase.TestData.out;
records = load_epoch_records(testCase.TestData.cfg);
epoched = arrayfun(@(s) ~isequal(s.qc.checked, {'badChannelFraction'}), ...
                   out.result.subjects);
verifyEqual(testCase, sort({records.id}), sort({out.result.subjects(epoched).id}));
verifyFalse(testCase, ismember(out.dataset.badSubject, {records.id}));
for k = 1:numel(records)
    s = out.result.subjects(strcmp({out.result.subjects.id}, records(k).id));
    verifyEqual(testCase, records(k).include, s.qc.include);
    verifyEqual(testCase, size(records(k).EEG.data, 3), numel(records(k).labels.condition));
end
end

%% Extensions on the demo's derivatives

function test_graph_and_stats_on_demo(testCase)
assumeTrue(testCase, exist('community_louvain', 'file') == 2, ...
           'The Brain Connectivity Toolbox is not available.');
cfg = testCase.TestData.cfg;
included = testCase.TestData.included;
bad = testCase.TestData.out.dataset.badSubject;
n = numel(included);

cfg.graph.densities = [0.2 0.3];
cfg.graph.modularityRepeats = 2;
graph = run_graph_analysis(cfg);
verifyEmpty(testCase, setxor(unique(cellstr(string(graph.densityAUC.recording))), included), ...
            'Graph summaries must cover exactly the QC-included recordings.');
verifyTrue(testCase, any(strcmp(cellstr(string(graph.skipped.recording)), bad)));

% With n recordings the exact sign-flip test has 2^n sign patterns, so no
% two-sided p-value can fall below 2/2^n.
cfg.stats.graph.minSubjects = n;
cfg.stats.nbs.minSubjects   = n;
cfg.stats.graph.nPermutations = 999;
cfg.stats.nbs.nPermutations   = 999;
stats = run_group_inference(cfg);
T = stats.graph.tests;
verifyNotEmpty(testCase, T);
verifyTrue(testCase, all(T.nSubjects == n));
verifyTrue(testCase, all(T.exactPermutation));
p = T.pPermutation(~isnan(T.pPermutation));
verifyGreaterThanOrEqual(testCase, min(p), 2 / 2^n - 1e-12);
verifyTrue(testCase, isfile(fullfile(cfg.paths.derivatives, 'stats', 'stats_results.mat')));
end

function test_vigilance_on_demo(testCase)
cfg = testCase.TestData.cfg;
included = testCase.TestData.included;
vig = run_vigilance_analysis(cfg);
verifyEmpty(testCase, setxor({vig.perRecording.id}, included));
verifyNotEmpty(testCase, vig.groupTests);
verifyTrue(testCase, all(vig.groupTests.n <= numel(included)));
verifyTrue(testCase, isfile(fullfile(cfg.paths.derivatives, 'vigilance', 'vigilance_results.mat')));
end

function test_powercorr_mi_on_demo(testCase)
cfg = testCase.TestData.cfg;
included = testCase.TestData.included;
pcmi = run_powercorr_mi(cfg);
verifyEmpty(testCase, setxor({pcmi.recordings.id}, included));

% Samples pooled per band = epochs x samples inside the shared window.
records = load_epoch_records(cfg);
t = double(records(1).EEG.times(:))' / 1000;
w = cfg.connectivity.windowSec;
nWindow = sum(t >= w(1) & t <= w(2));
nBands = numel(cfg.connectivity.bands);
for k = 1:numel(pcmi.recordings)
    results = pcmi.recordings(k).connectivity.results;
    results = results(~[results.skipped]);
    verifyNotEmpty(testCase, results);
    for r = 1:numel(results)
        verifyEqual(testCase, results(r).nSamplesPerBand, ...
                    repmat(results(r).nTrials * nWindow, 1, nBands));
        C = results(r).powercorr;
        verifyTrue(testCase, all(isfinite(C(:))));
        verifyEqual(testCase, C, permute(C, [2 1 3]), 'AbsTol', 1e-12);
    end
end
end

function test_source_on_demo(testCase)
assumeTrue(testCase, exist('ft_prepare_leadfield', 'file') == 2 && ...
                     exist('ft_sourceanalysis', 'file') == 2 && ...
                     exist('ft_sourceinterpolate', 'file') == 2, ...
           'FieldTrip source functions are unavailable.');
cfg = testCase.TestData.cfg;
included = testCase.TestData.included;
src = run_source_analysis(cfg);

verifyEmpty(testCase, setxor({src.recordings.id}, included));
% Every demo recording keeps the full montage, so one leadfield serves all.
verifyEqual(testCase, src.nLeadfieldsComputed, 1);

nROI = numel(cfg.source.rois);
nBands = numel(cfg.connectivity.bands);
for k = 1:numel(src.recordings)
    verifyEqual(testCase, src.recordings(k).matchedFraction, 1);
    conn = src.recordings(k).connectivity;
    verifyEqual(testCase, numel(conn.roiLabels), nROI);
    results = conn.results(~[conn.results.skipped]);
    verifyNotEmpty(testCase, results);
    verifyEqual(testCase, size(results(1).dwpli), [nROI nROI nBands]);
end
end
