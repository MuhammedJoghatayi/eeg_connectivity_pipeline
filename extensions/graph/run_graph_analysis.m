function graph = run_graph_analysis(cfg)
%RUN_GRAPH_ANALYSIS Compute BCT graph metrics from core connectivity outputs.
%
%   graph = run_graph_analysis(cfg)
%
% Settings come from cfg.graph; the seed, overwrite and verbose flags come
% from the top level of cfg. BCT must be on the path (setup(cfg) adds
% cfg.paths.bct).
%
% Reads <derivatives>/subjects/*.mat from run_pipeline. It doesn't rerun
% preprocessing or connectivity and doesn't touch core files.
%
% Outputs are written under <derivatives>/graph:
%   graph_results.mat
%   graph_weighted_global.csv
%   graph_thresholded_global.csv
%   graph_weighted_nodes.csv
%   graph_thresholded_nodes.csv
%   graph_density_auc.csv
%   graph_skipped.csv
%
% The long tables feed extensions/stats; no statistical test runs here.

gcfg = cfg.graph;
gcfg.rngSeed   = cfg.rngSeed;
gcfg.overwrite = cfg.overwrite;
gcfg.verbose   = cfg.verbose;
validate_graph_config(gcfg);

subjectDir = fullfile(cfg.paths.derivatives, 'subjects');
outDir = fullfile(cfg.paths.derivatives, 'graph');
if ~isfolder(subjectDir)
    error('run_graph_analysis:noSubjects', ...
          'Core subject directory does not exist: %s', subjectDir);
end
if ~isfolder(outDir)
    mkdir(outDir);
end

matFile = fullfile(outDir, 'graph_results.mat');
if isfile(matFile) && ~gcfg.overwrite
    error('run_graph_analysis:existingOutput', ...
          ['Output already exists: %s. Use a fresh derivatives directory, or ' ...
           'set cfg.overwrite = true to recompute. Rerun upstream stages first ' ...
           'if inputs or core settings changed.'], matFile);
end

% compute_graph_metrics_bct checks for BCT too, but checking once here
% fails before any subject file is read.
probe = [0 0.9 0.6; 0.9 0 0.4; 0.6 0.4 0];
probeOpts = metric_options(gcfg, 'dwpli');
probeOpts.smallWorld.enabled = false;
compute_graph_metrics_bct(probe, gcfg.densities(1), probeOpts);

rng(gcfg.rngSeed);

listing = dir(fullfile(subjectDir, '*.mat'));
if isempty(listing)
    error('run_graph_analysis:noSubjectFiles', ...
          'No per-recording .mat files found in %s.', subjectDir);
end
[~, order] = sort({listing.name});
listing = listing(order);

weightedGlobal = struct([]);
thresholdGlobal = struct([]);
weightedNodes = struct([]);
thresholdNodes = struct([]);
aucRows = struct([]);
skippedRows = struct([]);

for f = 1:numel(listing)
    loaded = load(fullfile(subjectDir, listing(f).name), 'result');
    if ~isfield(loaded, 'result')
        skippedRows = add_skip(skippedRows, listing(f).name, '', '', '', ...
                               'subject file has no result struct');
        continue;
    end
    result = loaded.result;
    id = result.id;

    if ~isfield(result, 'conn') || isempty(result.conn)
        reason = 'core connectivity unavailable';
        if isfield(result, 'qc') && isfield(result.qc, 'reasons') ...
                && ~isempty(result.qc.reasons)
            reason = sprintf('%s: %s', reason, strjoin(result.qc.reasons, '; '));
        end
        skippedRows = add_skip(skippedRows, id, '', '', '', reason);
        continue;
    end

    conn = result.conn;
    for c = 1:numel(conn.results)
        entry = conn.results(c);
        if ~condition_selected(entry.label, gcfg.conditions)
            continue;
        end
        if entry.skipped
            skippedRows = add_skip(skippedRows, id, entry.label, '', '', entry.reason);
            continue;
        end

        for m = 1:numel(gcfg.measures)
            measure = lower(gcfg.measures{m});
            if ~isfield(entry, measure) || isempty(entry.(measure))
                skippedRows = add_skip(skippedRows, id, entry.label, measure, '', ...
                                       'measure not present in core connectivity output');
                continue;
            end
            data = entry.(measure);

            for b = 1:numel(conn.bandNames)
                band = conn.bandNames{b};
                if size(data, 3) < b
                    skippedRows = add_skip(skippedRows, id, entry.label, measure, band, ...
                                           'band index is missing from the connectivity matrix');
                    continue;
                end
                W = data(:, :, b);
                opts = metric_options(gcfg, measure);

                try
                    gm = compute_graph_metrics_bct(W, gcfg.densities, opts);
                catch ME
                    if is_graph_input_error(ME.identifier)
                        skippedRows = add_skip(skippedRows, id, entry.label, measure, band, ...
                                               sprintf('%s: %s', ME.identifier, ME.message));
                        continue;
                    end
                    rethrow(ME);
                end

                base = base_row(id, entry.label, entry.nTrials, measure, band, gm.qc);

                wr = base;
                wr.meanStrength = gm.weighted.meanStrength;
                wr.meanClustering = gm.weighted.meanClustering;
                wr.globalEfficiency = gm.weighted.globalEfficiency;
                weightedGlobal = append_struct(weightedGlobal, wr);

                for node = 1:numel(conn.channelLabels)
                    nr = base;
                    nr.node = conn.channelLabels{node};
                    nr.strength = gm.weighted.nodeStrength(node);
                    nr.clustering = gm.weighted.nodeClustering(node);
                    weightedNodes = append_struct(weightedNodes, nr);
                end

                for d = 1:numel(gm.thresholded)
                    t = gm.thresholded(d);
                    tr = base;
                    tr.targetDensity = t.targetDensity;
                    tr.achievedDensity = t.achievedDensity;
                    tr.nEdges = t.nEdges;
                    tr.meanDegree = t.meanDegree;
                    tr.meanClustering = t.meanClustering;
                    tr.globalEfficiency = t.globalEfficiency;
                    tr.connected = t.connected;
                    tr.largestComponentFraction = t.largestComponentFraction;
                    tr.characteristicPathLength = t.characteristicPathLength;
                    tr.modularityQ = t.modularityQ;
                    tr.nModules = t.nModules;
                    tr.smallWorldGamma = t.smallWorldGamma;
                    tr.smallWorldLambda = t.smallWorldLambda;
                    tr.smallWorldSigma = t.smallWorldSigma;
                    tr.nRandomRequested = t.nRandomRequested;
                    tr.nRandomUsable = t.nRandomUsable;
                    thresholdGlobal = append_struct(thresholdGlobal, tr);

                    for node = 1:numel(conn.channelLabels)
                        nr = base;
                        nr.targetDensity = t.targetDensity;
                        nr.achievedDensity = t.achievedDensity;
                        nr.node = conn.channelLabels{node};
                        nr.degree = t.nodeDegree(node);
                        nr.clustering = t.nodeClustering(node);
                        nr.module = NaN;
                        if ~isempty(t.partition)
                            nr.module = t.partition(node);
                        end
                        thresholdNodes = append_struct(thresholdNodes, nr);
                    end
                end

                ar = base;
                ar.nDensities = numel(gm.thresholded);
                ar.meanClustering_aucDensity = density_auc(gm.thresholded, 'meanClustering');
                ar.globalEfficiency_aucDensity = density_auc(gm.thresholded, 'globalEfficiency');
                ar.characteristicPathLength_aucDensity = ...
                    density_auc(gm.thresholded, 'characteristicPathLength');
                ar.modularityQ_aucDensity = density_auc(gm.thresholded, 'modularityQ');
                ar.smallWorldSigma_aucDensity = density_auc(gm.thresholded, 'smallWorldSigma');
                ar.nValidCharPathDensities = sum(isfinite([gm.thresholded.characteristicPathLength]));
                ar.nValidSmallWorldDensities = sum(isfinite([gm.thresholded.smallWorldSigma]));
                aucRows = append_struct(aucRows, ar);

                if gcfg.verbose
                    fprintf('  graph %-10s %-26s %-5s %-8s (%d trials)\n', ...
                            id, entry.label, measure, band, entry.nTrials);
                end
            end
        end
    end
end

graph.config = gcfg;
graph.matlabVersion = version;
graph.weightedGlobal = struct_table(weightedGlobal);
graph.thresholdedGlobal = struct_table(thresholdGlobal);
graph.weightedNodes = struct_table(weightedNodes);
graph.thresholdedNodes = struct_table(thresholdNodes);
graph.densityAUC = struct_table(aucRows);
graph.skipped = struct_table(skippedRows);
save(matFile, 'graph', '-v7.3');
write_current_table(graph.weightedGlobal, fullfile(outDir, 'graph_weighted_global.csv'));
write_current_table(graph.thresholdedGlobal, fullfile(outDir, 'graph_thresholded_global.csv'));
write_current_table(graph.weightedNodes, fullfile(outDir, 'graph_weighted_nodes.csv'));
write_current_table(graph.thresholdedNodes, fullfile(outDir, 'graph_thresholded_nodes.csv'));
write_current_table(graph.densityAUC, fullfile(outDir, 'graph_density_auc.csv'));
write_current_table(graph.skipped, fullfile(outDir, 'graph_skipped.csv'));
if height(graph.skipped) > 0
    fprintf('graph: %d input(s) skipped; reasons in %s\n', ...
            height(graph.skipped), fullfile(outDir, 'graph_skipped.csv'));
end

if gcfg.verbose
    fprintf('Wrote graph extension outputs to %s\n', outDir);
end

end

% =========================================================================

function validate_graph_config(gcfg)

required = {'measures', 'conditions', 'densities', 'dwpliNegativePolicy', ...
            'otherNegativePolicy', 'symmetryTolerance', 'modularityRepeats', ...
            'smallWorld', 'rngSeed', 'overwrite', 'verbose'};
for k = 1:numel(required)
    if ~isfield(gcfg, required{k})
        error('run_graph_analysis:badConfig', ...
              'Graph config is missing cfg.graph.%s.', required{k});
    end
end
if isempty(gcfg.measures) || ~iscell(gcfg.measures)
    error('run_graph_analysis:badConfig', 'cfg.graph.measures must be a nonempty cell array.');
end

end

% -------------------------------------------------------------------------

function opts = metric_options(gcfg, measure)

if strcmpi(measure, 'dwpli')
    opts.negativeWeightPolicy = gcfg.dwpliNegativePolicy;
else
    opts.negativeWeightPolicy = gcfg.otherNegativePolicy;
end
opts.symmetryTolerance = gcfg.symmetryTolerance;
opts.modularityRepeats = gcfg.modularityRepeats;
opts.smallWorld = gcfg.smallWorld;

end

% -------------------------------------------------------------------------

function tf = condition_selected(label, conditions)

tf = isempty(conditions) || any(strcmp(conditions, label));

end

% -------------------------------------------------------------------------

function row = base_row(id, condition, nTrials, measure, band, qc)

row.recording = id;
row.condition = condition;
row.nTrials = nTrials;
row.measure = measure;
row.band = band;
row.nNodes = qc.nNodes;
row.negativeEdgeCount = qc.negativeEdgeCount;
row.negativeEdgeFraction = qc.negativeEdgeFraction;
row.maxAsymmetry = qc.maxAsymmetry;

end

% -------------------------------------------------------------------------

function rows = add_skip(rows, recording, condition, measure, band, reason)

r.recording = recording;
r.condition = condition;
r.measure = measure;
r.band = band;
r.reason = reason;
rows = append_struct(rows, r);

end

% -------------------------------------------------------------------------

function rows = append_struct(rows, row)

if isempty(rows)
    rows = row;
else
    rows(end + 1) = row; %#ok<AGROW>
end

end

% -------------------------------------------------------------------------

function T = struct_table(rows)

if isempty(rows)
    T = table();
else
    % One table row per struct element. Without 'AsArray', struct2table reads
    % a 1x1 struct with text fields of different lengths (a single skipped
    % row, say) as columns.
    T = struct2table(rows, 'AsArray', true);
end

end

% -------------------------------------------------------------------------

function write_current_table(T, filename)
% An empty current table has no CSV, including after an explicit overwrite.

if ~isempty(T) && height(T) > 0
    writetable(T, filename);
elseif isfile(filename)
    delete(filename);
end

end

% -------------------------------------------------------------------------

function value = density_auc(thresholded, field)

d = [thresholded.targetDensity];
y = [thresholded.(field)];
if numel(d) < 2 || any(~isfinite(y))
    value = NaN;
    return;
end
value = trapz(d, y) / (d(end) - d(1));

end

% -------------------------------------------------------------------------

function tf = is_graph_input_error(identifier)

known = {'compute_graph_metrics_bct:nonfinite', ...
         'compute_graph_metrics_bct:noPositiveEdges'};
tf = any(strcmp(identifier, known));

end
