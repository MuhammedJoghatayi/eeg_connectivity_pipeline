function tests = test_source()
%TEST_SOURCE ROI virtual channels, template geometry and source connectivity.
tests = functiontests(localfunctions);
end

%% ROI virtual channels

function test_first_pc_explains_variance_in_two_rois(testCase)
rng(1);
fs = 100;
nTime = 100;
nTrials = 8;
data.label = {'E1';'E2';'E3';'E4'};
data.fsample = fs;
data.time = repmat({(0:nTime-1)/fs}, 1, nTrials);
data.trial = cell(1,nTrials);
for t = 1:nTrials
    x = sin(2*pi*10*(0:nTime-1)/fs + 0.1*t) + 0.05*randn(1,nTime);
    y = cos(2*pi*6*(0:nTime-1)/fs + 0.2*t) + 0.05*randn(1,nTime);
    data.trial{t} = [x; 0.9*x + 0.05*randn(1,nTime); y; 0.8*y + 0.05*randn(1,nTime)];
end
filters = {[1 0 0 0],[0 1 0 0],[0 0 1 0],[0 0 0 1]};
roiMask = logical([1 1 0 0; 0 0 1 1]);
[virtual, d] = extract_roi_virtual_channels(data, filters, roiMask, {'R1';'R2'});
verifyEqual(testCase, size(virtual.trial{1}), [2 nTime]);
verifyGreaterThan(testCase, d.pcVarianceExplained(1), 90);
verifyGreaterThan(testCase, d.pcVarianceExplained(2), 90);
end

function test_empty_roi_is_dropped(testCase)
data.label = {'E1';'E2'};
data.fsample = 100;
data.time = {0:0.01:0.99, 0:0.01:0.99};
data.trial = {randn(2,100), randn(2,100)};
filters = {[1 0], [], [0 1]};
roiMask = logical([1 0 0; 0 1 0; 0 0 1]);
[virtual, d] = extract_roi_virtual_channels(data, filters, roiMask, {'A';'B';'C'});
verifyEqual(testCase, virtual.label, {'A';'C'});
verifyEqual(testCase, d.validROI, logical([1;0;1]));
end

function test_requires_two_valid_rois(testCase)
data.label = {'E1';'E2'};
data.fsample = 100;
data.time = {0:0.01:0.99};
data.trial = {randn(2,100)};
filters = {[1 0], []};
verifyError(testCase, @() extract_roi_virtual_channels( ...
    data, filters, logical([1 0;0 1]), {'A';'B'}), ...
    'extract_roi_virtual_channels:tooFewROIs');
end

%% Source connectivity

function test_shared_lagged_signal_increases_roi_dwpli(testCase)
% Adds a shared lagged signal; does not hold marginal power/SNR constant.
assumeTrue(testCase, exist('ft_freqanalysis','file') == 2 && ...
                     exist('ft_connectivityanalysis','file') == 2 && ...
                     exist('ft_selectdata','file') == 2, ...
           'FieldTrip connectivity functions are unavailable.');
rng(2);
fs = 250;
nTime = 250;
nPer = 24;
t = (0:nTime-1)/fs;
data.label = {'R1';'R2';'R3'};
data.fsample = fs;
data.trial = cell(1,2*nPer);
data.time = repmat({t},1,2*nPer);
labels.condition = [repmat({'Pre'},nPer,1); repmat({'Post'},nPer,1)];
labels.transition = repmat({''},2*nPer,1);
for k = 1:2*nPer
    phase = 2*pi*rand;
    base = sin(2*pi*10*t + phase);
    if k <= nPer
        r2 = randn(1,nTime);
    else
        r2 = 1.2*sin(2*pi*10*t + phase - pi/4) + 0.35*randn(1,nTime);
    end
    data.trial{k} = [base + 0.35*randn(1,nTime); r2; randn(1,nTime)];
end
scfg = compute_settings('dwpli', 12);
conn = compute_source_connectivity(data, labels, scfg);
pre = conn.results(strcmp({conn.results.label},'Pre')).dwpli(1,2,1);
post = conn.results(strcmp({conn.results.label},'Post')).dwpli(1,2,1);
verifyGreaterThan(testCase, post, pre);
end

function test_insufficient_trials_are_skipped(testCase)
assumeTrue(testCase, exist('ft_freqanalysis','file') == 2 && ...
                     exist('ft_connectivityanalysis','file') == 2 && ...
                     exist('ft_selectdata','file') == 2, ...
           'FieldTrip connectivity functions are unavailable.');
data.label = {'R1';'R2'};
data.fsample = 100;
data.time = repmat({0:0.01:0.99},1,4);
data.trial = {randn(2,100),randn(2,100),randn(2,100),randn(2,100)};
labels.condition = {'A';'A';'B';'B'};
labels.transition = repmat({''},4,1);
scfg = compute_settings('plv', 3);
conn = compute_source_connectivity(data, labels, scfg);
verifyTrue(testCase, all([conn.results.skipped]));
end

function scfg = compute_settings(measure, minTrials)
% cfg.source plus the shared values the runner injects.
cfg = config_example();
scfg = cfg.source;
scfg.bands = struct('name','alpha','range',[8 13]);
scfg.measures = {measure};
scfg.minTrialsPerCondition = minTrials;
end

%% Template anatomy and atlas

function test_standard_assets_and_rois_map(testCase)
assumeTrue(testCase, exist('ft_defaults','file') == 2 && ...
                     exist('ft_read_headmodel','file') == 2 && ...
                     exist('ft_sourceinterpolate','file') == 2, ...
           'FieldTrip template functions are unavailable.');
cfg = config_example();
scfg = cfg.source;
template = prepare_source_template(scfg);
verifyGreaterThan(testCase, size(template.sourcemodel.pos,1), 1000);
verifyTrue(testCase, any(strcmpi(template.electrodes.label,'Fz')));
verifyEqual(testCase, size(template.roiMask,1), numel(scfg.rois));
verifyTrue(testCase, all(sum(template.roiMask,2) >= scfg.minSourcesPerROI));
end

%% Reduced-grid LCMV integration

function test_reduced_grid_lcmv_runner(testCase)
assumeTrue(testCase, exist('ft_defaults','file') == 2 && ...
                     exist('ft_prepare_leadfield','file') == 2 && ...
                     exist('ft_timelockanalysis','file') == 2 && ...
                     exist('ft_sourceanalysis','file') == 2, ...
           'FieldTrip source functions are unavailable.');

temporary = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
cfg = config_example(temporary.Folder);
fullTemplate = prepare_source_template(cfg.source);

% Build a tiny source model from two real atlas ROIs so that the test exercises
% the actual BEM/LCMV path without computing thousands of leadfields.
a = find(fullTemplate.roiMask(1,:), 3, 'first');
b = find(fullTemplate.roiMask(2,:), 3, 'first');
assumeGreaterThanOrEqual(testCase, numel(a), 2);
assumeGreaterThanOrEqual(testCase, numel(b), 2);
idx = [a(:); b(:)];
small = struct();
small.headmodel = fullTemplate.headmodel;
small.electrodes = fullTemplate.electrodes;
small.sourcemodel.pos = fullTemplate.sourcemodel.pos(idx,:);
small.sourcemodel.inside = true(numel(idx),1);
small.sourcemodel.unit = 'mm';
small.sourcemodel.coordsys = 'mni';
small.roiMask = false(2,numel(idx));
small.roiMask(1,1:numel(a)) = true;
small.roiMask(2,numel(a)+(1:numel(b))) = true;
small.roiLabels = {'ROI1';'ROI2'};

labels32 = {'Fp1','AF3','F7','F3','FC1','FC5','T7','C3', ...
            'CP1','CP5','P7','P3','Pz','PO3','O1','Oz', ...
            'O2','PO4','P4','P8','CP6','CP2','C4','T8', ...
            'FC6','FC2','F4','F8','AF4','Fp2','Fz','Cz'};
nCh = 20;
use = labels32(1:nCh);
fs = 200;
nTime = 160;
nTrials = 12;
rng(3);
EEG.data = randn(nCh,nTime,nTrials);
EEG.srate = fs;
EEG.times = 1000*(0:nTime-1)/fs;
EEG.chanlocs = struct('labels', use);
rec.id = 'mock01';
rec.EEG = EEG;
rec.labels.condition = [repmat({'A'},6,1); repmat({'B'},6,1)];
rec.labels.transition = repmat({''},nTrials,1);

cfg.source.minMatchedChannels = 16;
cfg.source.minMatchedFraction = 0.8;
cfg.connectivity.minTrials = 5;
cfg.connectivity.bands = struct('name','alpha','range',[8 13]);
cfg.connectivity.measures = {'plv'};
cfg.connectivity.windowSec = [0.1 0.7];   % within the 0-0.795 s test epochs
cfg.verbose = false;
cfg.overwrite = true;
out = run_source_analysis(cfg, rec, small);
verifyTrue(testCase, isfolder(fullfile(cfg.paths.derivatives, 'source')));
verifyEqual(testCase, height(out.summary), 1);
verifyEqual(testCase, numel(out.recordings), 1);
verifyEqual(testCase, out.recordings(1).connectivity.roiLabels, {'ROI1';'ROI2'});
P = out.recordings(1).connectivity.results(1).plv;
verifyEqual(testCase, size(P,1), 2);
verifyEqual(testCase, size(P,2), 2);
verifyEqual(testCase, size(P,3), 1);
end

function test_existing_output_requires_explicit_overwrite(testCase)
folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
cfg = config_example(folder.Folder);
cfg.verbose = false;
cfg.overwrite = false;
mkdir(fullfile(cfg.paths.derivatives, 'subjects'));
outDir = fullfile(cfg.paths.derivatives, 'source');
if ~isfolder(outDir), mkdir(outDir); end
sentinel = 123;
file = fullfile(outDir, 'source_results.mat');
save(file, 'sentinel');
verifyError(testCase, @() run_source_analysis(cfg), 'run_source_analysis:existingOutput');
saved = load(file, 'sentinel');
verifyEqual(testCase, saved.sentinel, sentinel);
end
