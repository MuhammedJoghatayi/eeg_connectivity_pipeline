function tests = test_graph()
%TEST_GRAPH BCT metrics, density dependence and graph output integration.
tests = functiontests(localfunctions);
end

%% Graph metrics

function setupOnce(testCase)

needed = {'threshold_proportional', 'strengths_und', 'clustering_coef_wu', ...
          'efficiency_wei', 'density_und', 'degrees_und', ...
          'clustering_coef_bu', 'efficiency_bin', 'get_components', ...
          'distance_bin', 'charpath', 'community_louvain'};
for k = 1:numel(needed)
    assumeTrue(testCase, exist(needed{k}, 'file') == 2, ...
               sprintf('BCT function %s is unavailable.', needed{k}));
end

end

function opts = options()

opts.negativeWeightPolicy = 'error';
opts.symmetryTolerance = 1e-10;
opts.modularityRepeats = 3;
opts.smallWorld.enabled = false;
opts.smallWorld.nRandom = 10;
opts.smallWorld.rewireIterations = 2;

end

function W = unique_complete_graph(n)

W = zeros(n);
value = 1;
for i = 1:n
    for j = (i + 1):n
        W(i, j) = value;
        W(j, i) = value;
        value = value + 1;
    end
end
W = W / max(W(:));

end

function test_weighted_and_density_outputs(testCase)

W = unique_complete_graph(5);
gm = compute_graph_metrics_bct(W, [0.2 0.4], options());

verifyEqual(testCase, gm.qc.nNodes, 5);
verifyEqual(testCase, numel(gm.weighted.nodeStrength), 5);
verifyTrue(testCase, isfinite(gm.weighted.meanStrength));
verifyTrue(testCase, isfinite(gm.weighted.meanClustering));
verifyTrue(testCase, isfinite(gm.weighted.globalEfficiency));

verifyEqual(testCase, [gm.thresholded.targetDensity], [0.2 0.4], 'AbsTol', 1e-12);
verifyEqual(testCase, gm.thresholded(1).achievedDensity, 0.2, 'AbsTol', 1e-12);
verifyEqual(testCase, gm.thresholded(2).achievedDensity, 0.4, 'AbsTol', 1e-12);
verifyEqual(testCase, numel(gm.thresholded(1).nodeDegree), 5);

end

function test_negative_dwpli_can_be_truncated_and_logged(testCase)

W = unique_complete_graph(4);
W(1, 2) = -0.05;
W(2, 1) = -0.05;
opts = options();
opts.negativeWeightPolicy = 'zero';
gm = compute_graph_metrics_bct(W, 0.5, opts);

verifyEqual(testCase, gm.qc.negativeEdgeCount, 1);
verifyEqual(testCase, gm.qc.negativeEdgeFraction, 1 / 6, 'AbsTol', 1e-12);
verifyTrue(testCase, isfinite(gm.weighted.meanStrength));

end

function test_negative_non_dwpli_can_be_rejected(testCase)

W = unique_complete_graph(4);
W(1, 2) = -0.05;
W(2, 1) = -0.05;
verifyError(testCase, @() compute_graph_metrics_bct(W, 0.5, options()), ...
            'compute_graph_metrics_bct:negativeWeights');

end

function test_disconnected_graph_has_no_path_or_smallworld_value(testCase)

W = zeros(6);
W(1, 2) = 1.0; W(2, 1) = 1.0;
W(1, 3) = 0.9; W(3, 1) = 0.9;
W(2, 3) = 0.8; W(3, 2) = 0.8;
W(4, 5) = 0.2; W(5, 4) = 0.2;
W(5, 6) = 0.1; W(6, 5) = 0.1;

gm = compute_graph_metrics_bct(W, 0.2, options());
t = gm.thresholded(1);
verifyFalse(testCase, t.connected);
verifyTrue(testCase, isnan(t.characteristicPathLength));
verifyTrue(testCase, isnan(t.smallWorldSigma));
verifyLessThan(testCase, t.largestComponentFraction, 1);

end

function test_nonfinite_and_zero_graphs_are_rejected(testCase)

W = unique_complete_graph(4);
W(1, 2) = NaN; W(2, 1) = NaN;
verifyError(testCase, @() compute_graph_metrics_bct(W, 0.5, options()), ...
            'compute_graph_metrics_bct:nonfinite');

Z = zeros(4);
verifyError(testCase, @() compute_graph_metrics_bct(Z, 0.5, options()), ...
            'compute_graph_metrics_bct:noPositiveEdges');

end

%% Runner integration

function test_runner_writes_group_ready_long_tables(testCase)
temporary = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
folder = temporary.Folder;
subjectDir = fullfile(folder, 'derivatives', 'subjects');
mkdir(fullfile(folder, 'derivatives'));
mkdir(subjectDir);

W1 = [0 0.9 0.7 0.4; 0.9 0 0.6 0.3; 0.7 0.6 0 0.2; 0.4 0.3 0.2 0];
W2 = W1 * 0.8;

result.id = 'rec01';
result.qc.include = true;
result.qc.reasons = {};
result.conn.channelLabels = {'E1'; 'E2'; 'E3'; 'E4'};
result.conn.bandNames = {'alpha'};
result.conn.measures = {'dwpli'};
entry.label = 'Pre_Exposure_Switch';
entry.nTrials = 20;
entry.skipped = false;
entry.reason = '';
entry.dwpli = W1;
entry2 = entry;
entry2.label = 'Post_Exposure_Switch';
entry2.dwpli = W2;
result.conn.results = [entry entry2];
save(fullfile(subjectDir, 'rec01.mat'), 'result');

result.id = 'rec02';
result.qc.include = false;
result.qc.reasons = {'bad channels'};
result.conn = [];
save(fullfile(subjectDir, 'rec02.mat'), 'result');

cfg = config_example(folder);
cfg.graph.densities = [0.3 0.5];
cfg.graph.modularityRepeats = 2;
cfg.graph.smallWorld.enabled = false;
cfg.verbose = false;
cfg.overwrite = true;

graph = run_graph_analysis(cfg);

verifyEqual(testCase, height(graph.weightedGlobal), 2);
verifyEqual(testCase, height(graph.thresholdedGlobal), 4);
verifyEqual(testCase, height(graph.weightedNodes), 8);
verifyEqual(testCase, height(graph.thresholdedNodes), 16);
verifyEqual(testCase, height(graph.densityAUC), 2);
verifyGreaterThanOrEqual(testCase, height(graph.skipped), 1);
verifyTrue(testCase, any(strcmp(graph.skipped.recording, 'rec02')));

outDir = fullfile(cfg.paths.derivatives, 'graph');
verifyTrue(testCase, isfile(fullfile(outDir, 'graph_results.mat')));
verifyTrue(testCase, isfile(fullfile(outDir, 'graph_thresholded_global.csv')));
end

function test_overwrite_removes_obsolete_metric_and_skip_csvs(testCase)
folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
cfg = config_example(folder.Folder);
cfg.verbose = false;
cfg.overwrite = true;
cfg.graph.conditions = {};
cfg.graph.measures = {'dwpli'};
cfg.graph.densities = [0.5 0.8]; % the production contract is strictly (0, 1)
cfg.graph.modularityRepeats = 1;
cfg.graph.smallWorld.enabled = false;
subjectDir = fullfile(cfg.paths.derivatives, 'subjects');
mkdir(subjectDir);
subjectFile = fullfile(subjectDir, 'rec01.mat');
result.id = 'rec01';
result.qc.include = true;
result.qc.reasons = {};
result.conn.channelLabels = {'E1'; 'E2'; 'E3'; 'E4'};
result.conn.bandNames = {'alpha'};
result.conn.measures = {'dwpli'};
result.conn.results = struct('label', 'A', 'nTrials', 20, 'skipped', false, ...
    'reason', '', 'dwpli', unique_complete_graph(4));
usable = result;
save(subjectFile, 'result');
first = run_graph_analysis(cfg);
assertNotEmpty(testCase, first.weightedGlobal);
outDir = fullfile(cfg.paths.derivatives, 'graph');
fields = {'weightedGlobal', 'thresholdedGlobal', 'weightedNodes', ...
          'thresholdedNodes', 'densityAUC'};
files = {'graph_weighted_global.csv', 'graph_thresholded_global.csv', ...
         'graph_weighted_nodes.csv', 'graph_thresholded_nodes.csv', 'graph_density_auc.csv'};
for k = 1:numel(files)
    assertTrue(testCase, isfile(fullfile(outDir, files{k})));
end
notes = table(123, 'VariableNames', {'sentinel'});
writetable(notes, fullfile(outDir, 'unrelated.csv'));

% No usable graph remains: old metric CSVs must not survive the new MAT file.
result.conn = [];
result.qc.include = false;
result.qc.reasons = {'synthetic exclusion'};
save(subjectFile, 'result');
second = run_graph_analysis(cfg);
saved = load(fullfile(outDir, 'graph_results.mat'), 'graph');
for k = 1:numel(files)
    verifyEmpty(testCase, second.(fields{k}));
    verifyEmpty(testCase, saved.graph.(fields{k}));
    verifyFalse(testCase, isfile(fullfile(outDir, files{k})));
end
assertNotEmpty(testCase, second.skipped);
assertTrue(testCase, isfile(fullfile(outDir, 'graph_skipped.csv')));

% Recovery recreates current metric exports and removes the obsolete skip CSV.
result = usable;
save(subjectFile, 'result');
third = run_graph_analysis(cfg);
saved = load(fullfile(outDir, 'graph_results.mat'), 'graph');
verifyEmpty(testCase, third.skipped);
verifyEmpty(testCase, saved.graph.skipped);
verifyFalse(testCase, isfile(fullfile(outDir, 'graph_skipped.csv')));
for k = 1:numel(files)
    T = readtable(fullfile(outDir, files{k}));
    verifyEqual(testCase, height(T), height(third.(fields{k})));
    verifyEqual(testCase, saved.graph.(fields{k}), third.(fields{k}));
end
verifyEqual(testCase, readtable(fullfile(outDir, 'unrelated.csv')), notes);
end

function test_existing_output_requires_explicit_overwrite(testCase)
folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
cfg = config_example(folder.Folder);
cfg.verbose = false;
cfg.overwrite = false;
mkdir(fullfile(cfg.paths.derivatives, 'subjects'));
outDir = fullfile(cfg.paths.derivatives, 'graph');
if ~isfolder(outDir), mkdir(outDir); end
sentinel = 123;
file = fullfile(outDir, 'graph_results.mat');
save(file, 'sentinel');
csvFile = fullfile(outDir, 'graph_skipped.csv');
prior = table(sentinel, 'VariableNames', {'sentinel'});
writetable(prior, csvFile);
verifyError(testCase, @() run_graph_analysis(cfg), 'run_graph_analysis:existingOutput');
saved = load(file, 'sentinel');
verifyEqual(testCase, saved.sentinel, sentinel);
verifyEqual(testCase, readtable(csvFile), prior);
end
