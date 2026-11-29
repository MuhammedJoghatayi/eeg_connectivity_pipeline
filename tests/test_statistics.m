function tests = test_statistics()
%TEST_STATISTICS Paired sign flips, FDR, NBS and output integration.
tests = functiontests(localfunctions);
end

%% Paired inference and FDR

function test_exact_signflip_detects_consistent_effect(testCase)
rng(11);
x = [0.7 0.9 1.1 0.8 1.0 1.2 0.6 0.95]';
out = paired_signflip_test(x, 1000);
verifyTrue(testCase, out.exact);
verifyLessThan(testCase, out.pPermutation, 0.05);
verifyGreaterThan(testCase, out.tObserved, 0);
verifyGreaterThan(testCase, out.dz, 0);
end

function test_balanced_null_is_not_significant(testCase)
rng(11);
x = [-1 -0.8 -0.5 -0.2 0.2 0.5 0.8 1]';
out = paired_signflip_test(x, 1000);
verifyGreaterThan(testCase, out.pPermutation, 0.20);
verifyEqual(testCase, out.mean, 0, 'AbsTol', 1e-12);
end

function test_bh_adjustment_is_monotone_and_controls(testCase)
rng(11);
p = [0.001 0.01 0.04 0.20 0.9]';
[q, rejected] = fdr_bh(p, 0.05);
verifyTrue(testCase, all(diff(q) >= -1e-12));
verifyTrue(testCase, rejected(1));
verifyTrue(testCase, rejected(2));
verifyFalse(testCase, rejected(5));
verifyTrue(testCase, all(q >= p - 1e-12));
end

%% Network-based statistic

function test_planted_connected_subnetwork_is_detected(testCase)
rng(23);
[X, labels, bands] = planted_data();
opts = options();
out = nbs_signflip(X, labels, bands, opts);
verifyNotEmpty(testCase, out.components);
p = [out.components.pFWE_withinContrast];
verifyLessThan(testCase, min(p), 0.05);
[~, k] = min(p);
verifyGreaterThanOrEqual(testCase, out.components(k).nEdges, 3);
verifyEqual(testCase, out.components(k).band, 'alpha');
end

function test_null_data_does_not_produce_significant_component(testCase)
rng(23);
n = 8; nodes = 6;
X = zeros(n, nodes, nodes, 1);
% Deterministic balanced edge patterns around zero.
pattern = [-1 -0.7 -0.4 -0.1 0.1 0.4 0.7 1]';
for i = 1:nodes
    for j = (i+1):nodes
        scale = 0.1 + 0.01 * (i+j);
        X(:,i,j,1) = scale * pattern;
        X(:,j,i,1) = X(:,i,j,1);
    end
end
opts = options();
out = nbs_signflip(X, arrayfun(@(k) sprintf('E%d',k),1:nodes,'UniformOutput',false), ...
                   {'alpha'}, opts);
if ~isempty(out.components)
    verifyGreaterThan(testCase, min([out.components.pFWE_withinContrast]), 0.05);
else
    verifyEmpty(testCase, out.components);
end
end

function test_two_sided_keeps_positive_and_negative_components_separate(testCase)
rng(23);
n=8; nodes=6; X=zeros(n,nodes,nodes,1);
a = [0.7 0.8 0.9 1.0 1.1 1.2 0.85 1.05]';
for e = [1 2; 2 3]'
    i=e(1); j=e(2); X(:,i,j,1)=a; X(:,j,i,1)=a;
end
for e = [4 5; 5 6]'
    i=e(1); j=e(2); X(:,i,j,1)=-a; X(:,j,i,1)=-a;
end
opts=options();
out=nbs_signflip(X,arrayfun(@(k)sprintf('E%d',k),1:nodes,'UniformOutput',false),{'alpha'},opts);
signs=[out.components.sign];
verifyTrue(testCase, any(signs==1));
verifyTrue(testCase, any(signs==-1));
end

function [X, labels, bands] = planted_data()
n=8; nodes=6; bands={'theta','alpha'};
X=zeros(n,nodes,nodes,2);
% Small balanced nuisance variation.
base=[-0.06 -0.04 -0.02 -0.01 0.01 0.02 0.04 0.06]';
for b=1:2
  for i=1:nodes
    for j=(i+1):nodes
      v=(0.3+0.02*(i+j+b))*base;
      X(:,i,j,b)=v; X(:,j,i,b)=v;
    end
  end
end
amp=[0.55 0.62 0.68 0.74 0.81 0.88 0.71 0.78]';
edges=[1 2;2 3;1 3];
for k=1:size(edges,1)
    i=edges(k,1); j=edges(k,2);
    X(:,i,j,2)=X(:,i,j,2)+amp;
    X(:,j,i,2)=X(:,i,j,2);
end
labels=arrayfun(@(k)sprintf('E%d',k),1:nodes,'UniformOutput',false);
end

function opts=options()
opts.primaryThresholdT=3.1;
opts.nPermutations=999;
opts.alpha=0.05;
opts.tail='two-sided';
opts.componentStatistic='extent';
opts.correctAcrossBands=true;
end

%% Runner integration

function test_runner_writes_group_outputs_and_detects_planted_effect(testCase)
rng(7);
temporary = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
root = temporary.Folder;
deriv=fullfile(root,'derivatives'); mkdir(deriv);
subjectDir=fullfile(deriv,'subjects'); mkdir(subjectDir);
graphDir=fullfile(deriv,'graph'); mkdir(graphDir);

graph.densityAUC = build_mock_data(subjectDir);
graph.config = struct();
save(fullfile(graphDir,'graph_results.mat'),'graph');

cfg=config_example(root);
cfg.stats.graph.metrics={'globalEfficiency_aucDensity'};
cfg.stats.graph.bands={'alpha'};
cfg.stats.graph.nPermutations=999;
cfg.stats.graph.minSubjects=6;
cfg.stats.nbs.bands={'alpha'};
cfg.stats.nbs.primaryThresholdT=3.1;
cfg.stats.nbs.nPermutations=999;
cfg.stats.nbs.minSubjects=6;
cfg.stats.nbs.correctAcrossContrasts=false;
cfg.verbose=false;
cfg.overwrite=true;
stats=run_group_inference(cfg);

verifyGreaterThanOrEqual(testCase,height(stats.graph.tests),2);
prepost=textrow(stats.graph.tests.contrast,'PrePost_Switch');
verifyTrue(testCase,any(stats.graph.tests.pPermutation(prepost)<0.05));
verifyNotEmpty(testCase,stats.nbs.components);
alphaComp=textrow(stats.nbs.components.band,'alpha');
verifyTrue(testCase,any(stats.nbs.components.pFWE_global(alphaComp)<0.05));

outDir=fullfile(cfg.paths.derivatives,'stats');
verifyTrue(testCase,isfile(fullfile(outDir,'stats_results.mat')));
verifyTrue(testCase,isfile(fullfile(outDir,'graph_permutation_tests.csv')));
verifyTrue(testCase,isfile(fullfile(outDir,'nbs_components.csv')));
verifyTrue(testCase,isfile(fullfile(outDir,'nbs_subject_inclusion.csv')));
end

function T=build_mock_data(subjectDir)
n=8; nodes=6; labels=arrayfun(@(k)sprintf('E%d',k),1:nodes,'UniformOutput',false)';
conds={'Pre_Exposure_Switch','Post_Exposure_Switch', ...
       'Pre_Exposure_NonSwitch','Post_Exposure_NonSwitch'};
rows=struct([]);
amp=[0.50 0.56 0.62 0.68 0.74 0.80 0.60 0.72]';
for s=1:n
    id=sprintf('rec%02d',s);
    result.id=id; result.qc.include=true; result.qc.reasons={};
    result.conn.channelLabels=labels;
    result.conn.bandNames={'alpha'};
    result.conn.measures={'dwpli'};
    entries=struct([]);
    for c=1:numel(conds)
        e.label=conds{c}; e.nTrials=24; e.skipped=false; e.reason='';
        W=zeros(nodes);
        nuisance=0.01*s;
        for i=1:nodes
            for j=(i+1):nodes
                W(i,j)=0.2+nuisance+0.002*(i+j);
                W(j,i)=W(i,j);
            end
        end
        if strcmp(conds{c},'Post_Exposure_Switch')
            edges=[1 2;2 3;1 3];
            for k=1:size(edges,1)
                i=edges(k,1); j=edges(k,2);
                W(i,j)=W(i,j)+amp(s); W(j,i)=W(i,j);
            end
        end
        e.dwpli=W;
        entries=append(entries,e);

        r.recording=id; r.condition=conds{c}; r.nTrials=24; r.measure='dwpli'; r.band='alpha';
        r.nNodes=nodes; r.negativeEdgeCount=0; r.negativeEdgeFraction=0; r.maxAsymmetry=0;
        % Planted graph effect only for Post-Switch.
        r.meanClustering_aucDensity=0.4;
        r.globalEfficiency_aucDensity=0.5 + (strcmp(conds{c},'Post_Exposure_Switch') * (0.08 + 0.005*s));
        r.characteristicPathLength_aucDensity=1.2;
        r.modularityQ_aucDensity=0.3;
        r.smallWorldSigma_aucDensity=NaN;
        r.nDensities=5; r.nValidCharPathDensities=5; r.nValidSmallWorldDensities=0;
        rows=append(rows,r);
    end
    result.conn.results=entries;
    save(fullfile(subjectDir,[id '.mat']),'result');
end
T=struct2table(rows,'AsArray',true);
end

function rows=append(rows,row)
if isempty(rows),rows=row;else,rows(end+1)=row;end %#ok<AGROW>
end

function tf=textrow(values,target)
if iscell(values),tf=strcmp(values,target);elseif isstring(values),tf=values==string(target);else,tf=strcmp(cellstr(values),target);end
end

%% Independent NBS verification (fixed fixtures; no EEG toolboxes)

function test_nbs_reference_manual_signed_extent(testCase)
[X, labels, expectedT] = nbs_manual_fixture();
opts = options(); opts.nPermutations = 63;
[actual, reference] = nbs_compare_seeded(testCase, X, labels, {'alpha'}, opts, 4101);
verifyEqual(testCase, actual.tObserved, expectedT, 'AbsTol', 1e-12);
verifyEqual(testCase, numel(actual.components), 3);
verifyEqual(testCase, sort([actual.components.nEdges]), [1 2 2]);
nbs_verify_named_component(testCase, actual, 1, [1 2;2 3], 2);
nbs_verify_named_component(testCase, actual, 1, [5 6], 1);
nbs_verify_named_component(testCase, actual, -1, [3 4;4 5], 2);
verifyFalse(testCase, any([reference.components.nodeIndices] == 7));
% Positive and negative paths both touch node 3 and must remain separate.
end

function test_nbs_reference_manual_intensity_and_tails(testCase)
[X, labels] = nbs_manual_fixture();
opts = options(); opts.nPermutations = 63; opts.componentStatistic = 'intensity';
actual = nbs_compare_seeded(testCase, X, labels, {'alpha'}, opts, 4102);
nbs_verify_named_component(testCase, actual, 1, [1 2;2 3], 9);
nbs_verify_named_component(testCase, actual, 1, [5 6], 4.25);
nbs_verify_named_component(testCase, actual, -1, [3 4;4 5], 10.5);
for direction = [1 -1]
    if direction == 1, opts.tail = 'positive'; else, opts.tail = 'negative'; end
    oneTail = nbs_compare_seeded(testCase, X, labels, {'alpha'}, opts, 4103);
    verifyTrue(testCase, all([oneTail.components.sign] == direction));
    verifyEqual(testCase, numel(oneTail.components), 1 + (direction == 1));
end
end

function test_nbs_reference_exact_small_n_probabilities(testCase)
n = 6; X = zeros(n,4,4);
X(:,1,2) = 1; X(:,2,1) = 1; X(:,2,3) = 1; X(:,3,2) = 1;
opts = options(); opts.nPermutations = 255;
S = nbs_all_signs(n);
reference = nbs_reference(X, opts, S, true);
assertEqual(testCase, numel(reference.components), 1);
verifyEqual(testCase, sum(reference.nullMax == 2), 2);
verifyEqual(testCase, reference.components.pValue, 2/64);
opts.tail = 'positive';
positive = nbs_reference(X, opts, S, true);
verifyEqual(testCase, positive.components.pValue, 1/64);
opts.tail = 'negative';
negative = nbs_reference(-X, opts, S, true);
verifyEqual(testCase, negative.components.pValue, 1/64);
opts.tail = 'two-sided';
labels = {'A','B','C','D'};
[actual, ~, draws] = nbs_compare_seeded(testCase, X, labels, {'alpha'}, opts, 4104);
count = sum(all(draws == 1, 1) | all(draws == -1, 1));
verifyEqual(testCase, actual.components.pFWE_withinContrast, (1+count)/256);
verifyEqual(testCase, size(actual.nullMax,1), 255);
fprintf('Small-N exact: two-sided=2/64, one-sided=1/64; production MC=%g (255 draws).\n', ...
    actual.components.pFWE_withinContrast);
end

function test_nbs_reference_shared_draws_across_bands(testCase)
[X, labels, bands] = nbs_multiband_fixture();
opts = options(); opts.nPermutations = 127;
[actual, reference, draws] = nbs_compare_seeded(testCase, X, labels, bands, opts, 4105);
verifyEqual(testCase, actual.nullMax, max(reference.nullByBand, [], 2));
verifyTrue(testCase, any(reference.nullByBand(:,1) ~= reference.nullByBand(:,2)));
opts.correctAcrossBands = false;
for b = 1:2
    singleBand = nbs_reference(X(:,:,:,b), opts, draws, false);
    verifyEqual(testCase, singleBand.nullMax, reference.nullByBand(:,b));
end
verifyError(testCase, @() nbs_signflip(X, labels, bands, opts), ...
    'nbs_signflip:bandCorrectionOff');
end

function test_nbs_reference_seeded_multiband_intensity(testCase)
[X, labels, bands] = nbs_multiband_fixture();
opts = options(); opts.nPermutations = 127; opts.componentStatistic = 'intensity';
nbs_compare_seeded(testCase, X, labels, bands, opts, 4106);
end

function test_nbs_reference_empty_and_zero_variance(testCase)
opts = options(); opts.nPermutations = 31;
actual = nbs_compare_seeded(testCase, zeros(6,4,4), {'A','B','C','D'}, ...
    {'alpha'}, opts, 4107);
verifyEmpty(testCase, actual.components);
verifyEqual(testCase, actual.nullMax, zeros(31,1));
verifyEqual(testCase, actual.tObserved, zeros(4));
X = zeros(6,4,4); X(:,1,2) = 1; X(:,2,1) = 1;
X(:,2,3) = -1; X(:,3,2) = -1;
opts.componentStatistic = 'intensity';
actual = nbs_compare_seeded(testCase, X, {'A','B','C','D'}, {'alpha'}, opts, 4108);
verifyEqual(testCase, actual.tObserved(1,2), Inf);
verifyEqual(testCase, actual.tObserved(2,3), -Inf);
verifyEqual(testCase, sort([actual.components.sign]), [-1 1]);
end

function test_nbs_reference_runner_multiplicity(testCase)
previous = rng; restore = onCleanup(@() rng(previous)); %#ok<NASGU>
folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
for n = [6 2] % exercises uncapped and capped Bonferroni p-values
    root = fullfile(folder.Folder, sprintf('n%d',n));
    cfg = config_example(root);
    cfg.verbose = false; cfg.overwrite = false; cfg.rngSeed = 4109;
    cfg.stats.graph.enabled = false;
    cfg.stats.nbs.bands = {'alpha'};
    cfg.stats.nbs.nPermutations = 127;
    cfg.stats.nbs.minSubjects = n;
    cfg.stats.nbs.correctAcrossContrasts = true;
    names = {'effect','empty','reverse','unavailable'};
    pairs = {{'A','B'},{'A','C'},{'B','A'},{'A','missing'}};
    for k = 1:4
        contrasts(k).name = names{k}; %#ok<AGROW>
        contrasts(k).description = names{k};
        contrasts(k).conditions = pairs{k};
        contrasts(k).coefficients = [-1 1];
    end
    cfg.stats.contrasts = contrasts;
    [D, labels] = nbs_write_runner_fixture(cfg.paths.derivatives, n);
    rng(cfg.rngSeed,'twister');
    result = run_group_inference(cfg);
    verifyEqual(testCase, height(result.nbs.tests), 3);
    verifyEmpty(testCase, result.nbs.raw{4});
    verifyEmpty(testCase, result.nbs.raw{2}.components);
    verifyEqual(testCase, height(result.skipped), 1);
    verifyTrue(testCase, all(textrow(result.skipped.contrast, 'unavailable')));
    C = result.nbs.components;
    assertNotEmpty(testCase, C);
    expected = min(1, 3*C.pFWE_withinContrast);
    verifyEqual(testCase, C.pFWE_global, expected);
    verifyEqual(testCase, C.significant, expected <= cfg.stats.nbs.alpha);
    if n == 6, verifyTrue(testCase, all(expected < 1));
    else, verifyTrue(testCase, all(expected == 1)); end
    % Even a tested contrast with no observed component consumes draws and
    % counts in the family; a skipped contrast does neither.
    rng(cfg.rngSeed, 'twister');
    allDraws = 2*(rand(n, 3*127) >= 0.5)-1;
    inputs = {D, zeros(size(D)), -D};
    opts = options(); opts.nPermutations = 127;
    for k = 1:3
        ref = nbs_reference(inputs{k}, opts, allDraws(:,(k-1)*127+(1:127)), false);
        verifyEqual(testCase, result.nbs.raw{k}.nullMax, ref.nullMax);
        nbs_verify_components(testCase, result.nbs.raw{k}.components, ref.components);
    end
    for k = 1:height(C)
        hit = textrow(result.nbs.edges.contrast, C.contrast{k}) & ...
            result.nbs.edges.componentId == C.componentId(k);
        verifyEqual(testCase, sum(hit), C.nEdges(k));
        verifyTrue(testCase, all(result.nbs.edges.pFWE_global(hit) == C.pFWE_global(k)));
    end
    cfg.overwrite = true; cfg.stats.nbs.correctAcrossContrasts = false;
    uncorrected = run_group_inference(cfg);
    verifyEqual(testCase, uncorrected.nbs.components.pFWE_global, C.pFWE_withinContrast);
    verifyEqual(testCase, uncorrected.nbs.components.pFWE_withinContrast, C.pFWE_withinContrast);
    verifyEqual(testCase, result.nbs.raw{1}.channelLabels, labels(:));
end
end

function [actual, reference, signs] = nbs_compare_seeded(testCase, X, labels, bands, opts, seed)
previous = rng; restore = onCleanup(@() rng(previous)); %#ok<NASGU>
rng(seed, 'twister'); signs = 2*(rand(size(X,1),opts.nPermutations) >= 0.5)-1;
rng(seed, 'twister'); actual = nbs_signflip(X, labels, bands, opts);
reference = nbs_reference(X, opts, signs, false);
verifyEqual(testCase, actual.tObserved, reference.tObserved, 'AbsTol', 1e-11);
verifyEqual(testCase, actual.nullMax, reference.nullMax, 'AbsTol', 1e-10);
nbs_verify_components(testCase, actual.components, reference.components);
end

function nbs_verify_components(testCase, actual, reference)
assertEqual(testCase, numel(actual), numel(reference));
for k = 1:numel(reference)
    r = reference(k);
    hit = find([actual.bandIndex] == r.bandIndex & [actual.sign] == r.sign & ...
        arrayfun(@(c) min(c.nodeIndices), actual) == min(r.nodeIndices));
    assertEqual(testCase, numel(hit), 1);
    a = actual(hit);
    verifyEqual(testCase, sort(a.nodeIndices), sort(r.nodeIndices));
    [aEdges, ai] = sortrows([a.edgeI(:),a.edgeJ(:)]);
    [rEdges, ri] = sortrows([r.edgeI(:),r.edgeJ(:)]);
    verifyEqual(testCase, aEdges, rEdges);
    verifyEqual(testCase, a.edgeT(ai), r.edgeT(ri), 'AbsTol', 1e-11);
    verifyEqual(testCase, a.nNodes, r.nNodes);
    verifyEqual(testCase, a.nEdges, r.nEdges);
    verifyEqual(testCase, a.statistic, r.statistic, 'AbsTol', 1e-10);
    verifyEqual(testCase, a.pFWE_withinContrast, r.pValue, 'AbsTol', 1e-12);
end
end

function nbs_verify_named_component(testCase, out, direction, edges, statistic)
hit = find([out.components.sign] == direction & ...
    arrayfun(@(c) min(c.nodeIndices), out.components) == min(edges(:)));
assertEqual(testCase, numel(hit), 1);
c = out.components(hit);
verifyEqual(testCase, sortrows([c.edgeI(:),c.edgeJ(:)]), sortrows(edges));
verifyEqual(testCase, c.statistic, statistic, 'AbsTol', 1e-12);
end

function [X, labels, T] = nbs_manual_fixture()
n = 6; nodes = 7; X = zeros(n,nodes,nodes); T = zeros(nodes);
q = [-5 -3 -1 1 3 5]' / sqrt(14); % mean 0, sample variance 1
edges = [1 2 4;2 3 5;3 4 -4.5;4 5 -6;5 6 4.25;1 6 2.5;2 4 -2];
for k = 1:size(edges,1)
    i = edges(k,1); j = edges(k,2); t = edges(k,3);
    X(:,i,j) = q + t/sqrt(n); X(:,j,i) = X(:,i,j);
    T(i,j) = t; T(j,i) = t;
end
for i = 1:nodes, X(:,i,i) = 99; end % self-connections must be ignored
labels = arrayfun(@(k) sprintf('N%d',k),1:nodes,'UniformOutput',false);
end

function [X, labels, bands] = nbs_multiband_fixture()
previous = rng; restore = onCleanup(@() rng(previous)); %#ok<NASGU>
rng(3401, 'twister');
n = 6; nodes = 5; X = zeros(n,nodes,nodes,2);
for i = 1:nodes
    for j = i+1:nodes
        common = randn(n,1);
        for b = 1:2
            v = 0.4*common + randn(n,1);
            if b == 1 && i <= 2 && j <= 3, v = v + 2; end
            if b == 2 && i >= 3, v = v - 2; end
            X(:,i,j,b) = v; X(:,j,i,b) = v;
        end
    end
end
labels = arrayfun(@(k) sprintf('N%d',k),1:nodes,'UniformOutput',false);
bands = {'alpha','beta'};
end

function signs = nbs_all_signs(n)
signs = zeros(n,2^n);
for k = 1:n, signs(k,:) = 2*double(bitget(uint32(0:2^n-1),k))-1; end
end

function [D, labels] = nbs_write_runner_fixture(derivatives, n)
subjectDir = fullfile(derivatives, 'subjects'); mkdir(subjectDir);
labels = {'A','B','C','D'};
D = zeros(n,4,4); amplitudes = linspace(0.1,0.15,n)';
D(:,1,2) = amplitudes; D(:,2,1) = amplitudes;
D(:,2,3) = amplitudes; D(:,3,2) = amplitudes;
for s = 1:n
    result.id = sprintf('fixture%02d',s);
    result.qc.include = true; result.qc.reasons = {};
    result.conn.channelLabels = labels(:);
    result.conn.bandNames = {'alpha'}; result.conn.measures = {'dwpli'};
    conditions = {'A','B','C'};
    for c = 1:3
        entry.label = conditions{c}; entry.nTrials = 80;
        entry.skipped = false; entry.reason = ''; entry.dwpli = zeros(4);
        if c == 2, entry.dwpli = squeeze(D(s,:,:)); end
        result.conn.results(c) = entry;
    end
    save(fullfile(subjectDir,[result.id '.mat']), 'result');
end
end

function test_overwrite_removes_obsolete_statistics_csvs(testCase)
folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
cfg = config_example(folder.Folder);
cfg.verbose = false;
cfg.overwrite = true;
cfg.stats.graph.metrics = {'globalEfficiency_aucDensity'};
cfg.stats.graph.bands = {'alpha'};
cfg.stats.graph.minSubjects = 6;
cfg.stats.graph.nPermutations = 31;
cfg.stats.nbs.bands = {'alpha'};
cfg.stats.nbs.minSubjects = 6;
cfg.stats.nbs.nPermutations = 31; % tests export state, not inferential calibration
subjectDir = fullfile(cfg.paths.derivatives, 'subjects');
graphDir = fullfile(cfg.paths.derivatives, 'graph');
mkdir(subjectDir);
mkdir(graphDir);
graph.densityAUC = build_mock_data(subjectDir);
save(fullfile(graphDir, 'graph_results.mat'), 'graph');
first = run_group_inference(cfg);
assertNotEmpty(testCase, first.graph.tests);
assertNotEmpty(testCase, first.nbs.components);
assertNotEmpty(testCase, first.nbs.edges);
outDir = fullfile(cfg.paths.derivatives, 'stats');
files = {'graph_permutation_tests.csv', 'nbs_tests.csv', 'nbs_components.csv', ...
         'nbs_edges.csv', 'nbs_subject_inclusion.csv', 'stats_skipped.csv'};
for k = 1:5
    assertTrue(testCase, isfile(fullfile(outDir, files{k})));
end
notes = table(123, 'VariableNames', {'sentinel'});
writetable(notes, fullfile(outDir, 'unrelated.csv'));

% Retest NBS with no suprathreshold component; graph contrasts now lack N.
cfg.stats.nbs.primaryThresholdT = 1e6;
cfg.stats.graph.minSubjects = 9;
second = run_group_inference(cfg);
saved = load(fullfile(outDir, 'stats_results.mat'), 'stats');
verifyEmpty(testCase, second.graph.tests);
verifyEmpty(testCase, second.nbs.components);
verifyEmpty(testCase, second.nbs.edges);
verifyEmpty(testCase, saved.stats.graph.tests);
verifyEmpty(testCase, saved.stats.nbs.components);
verifyEmpty(testCase, saved.stats.nbs.edges);
for k = [1 3 4]
    verifyFalse(testCase, isfile(fullfile(outDir, files{k})));
end
assertNotEmpty(testCase, second.nbs.tests);
assertNotEmpty(testCase, second.nbs.inclusion);
assertNotEmpty(testCase, second.skipped);
for k = [2 5 6]
    verifyTrue(testCase, isfile(fullfile(outDir, files{k})));
end

% Disabling both families also removes their old test, inclusion and skip CSVs.
cfg.stats.graph.enabled = false;
cfg.stats.nbs.enabled = false;
third = run_group_inference(cfg);
saved = load(fullfile(outDir, 'stats_results.mat'), 'stats');
verifyEqual(testCase, saved.stats.graph, third.graph);
verifyEqual(testCase, saved.stats.nbs, third.nbs);
verifyEmpty(testCase, saved.stats.graph.tests);
verifyEmpty(testCase, saved.stats.nbs.tests);
verifyEmpty(testCase, saved.stats.nbs.components);
verifyEmpty(testCase, saved.stats.nbs.edges);
verifyEmpty(testCase, saved.stats.nbs.inclusion);
verifyEmpty(testCase, saved.stats.skipped);
for k = 1:numel(files)
    verifyFalse(testCase, isfile(fullfile(outDir, files{k})));
end
verifyEqual(testCase, readtable(fullfile(outDir, 'unrelated.csv')), notes);
end

function test_existing_output_requires_explicit_overwrite(testCase)
folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
cfg = config_example(folder.Folder);
cfg.verbose = false;
cfg.overwrite = false;
mkdir(fullfile(cfg.paths.derivatives, 'subjects'));
outDir = fullfile(cfg.paths.derivatives, 'stats');
if ~isfolder(outDir), mkdir(outDir); end
sentinel = 123;
file = fullfile(outDir, 'stats_results.mat');
save(file, 'sentinel');
csvFile = fullfile(outDir, 'nbs_components.csv');
prior = table(sentinel, 'VariableNames', {'sentinel'});
writetable(prior, csvFile);
verifyError(testCase, @() run_group_inference(cfg), 'run_group_inference:existingOutput');
saved = load(file, 'sentinel');
verifyEqual(testCase, saved.sentinel, sentinel);
verifyEqual(testCase, readtable(csvFile), prior);
end
