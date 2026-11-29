function stats = run_group_inference(cfg)
%RUN_GROUP_INFERENCE Group graph permutation tests + paired NBS.
%
%   stats = run_group_inference(cfg)
%
% Settings come from cfg.stats; the seed, overwrite and verbose flags come
% from the top level of cfg.
%
% Reads only existing derivative products:
%   <derivatives>/graph/graph_results.mat
%   <derivatives>/subjects/*.mat
%
% Writes under <derivatives>/stats; upstream files aren't touched.

scfg = cfg.stats;
scfg.rngSeed   = cfg.rngSeed;
scfg.overwrite = cfg.overwrite;
scfg.verbose   = cfg.verbose;
validate_config(scfg);
rng(scfg.rngSeed);

outDir = fullfile(cfg.paths.derivatives, 'stats');
if ~isfolder(outDir), mkdir(outDir); end
matFile = fullfile(outDir, 'stats_results.mat');
if isfile(matFile) && ~scfg.overwrite
    error('run_group_inference:existingOutput', ...
          ['Output already exists: %s. Use a fresh derivatives directory, or ' ...
           'set cfg.overwrite = true to recompute. Rerun upstream stages first ' ...
           'if inputs or core settings changed.'], matFile);
end

stats.config = scfg;
stats.matlabVersion = version;
stats.graph.tests = table();
stats.nbs.tests = table();
stats.nbs.components = table();
stats.nbs.edges = table();
stats.nbs.inclusion = table();
stats.skipped = table();

skipRows = struct([]);

if scfg.graph.enabled
    [stats.graph.tests, graphSkips] = run_graph_permutation(cfg, scfg);
    skipRows = append_many(skipRows, graphSkips);
end

if scfg.nbs.enabled
    [stats.nbs, nbsSkips] = run_nbs_family(cfg, scfg);
    skipRows = append_many(skipRows, nbsSkips);
end

stats.skipped = struct_table(skipRows);
save(matFile, 'stats', '-v7.3');
write_current_table(stats.graph.tests, fullfile(outDir, 'graph_permutation_tests.csv'));
write_current_table(stats.nbs.tests, fullfile(outDir, 'nbs_tests.csv'));
write_current_table(stats.nbs.components, fullfile(outDir, 'nbs_components.csv'));
write_current_table(stats.nbs.edges, fullfile(outDir, 'nbs_edges.csv'));
write_current_table(stats.nbs.inclusion, fullfile(outDir, 'nbs_subject_inclusion.csv'));
write_current_table(stats.skipped, fullfile(outDir, 'stats_skipped.csv'));
if height(stats.skipped) > 0
    fprintf('stats: %d test(s) skipped; reasons in %s\n', ...
        height(stats.skipped), fullfile(outDir, 'stats_skipped.csv'));
end

if scfg.verbose
    fprintf('Wrote stats extension outputs to %s\n', outDir);
end

end

% =========================================================================

function [T, skips] = run_graph_permutation(cfg, scfg)
path = fullfile(cfg.paths.derivatives, 'graph', 'graph_results.mat');
if ~isfile(path)
    error('run_group_inference:noGraphResults', ...
          'Graph results not found: %s. Run run_graph_analysis(cfg) first.', path);
end
loaded = load(path, 'graph');
if ~isfield(loaded, 'graph') || ~isfield(loaded.graph, 'densityAUC')
    error('run_group_inference:badGraphResults', 'graph_results.mat lacks graph.densityAUC.');
end
G = loaded.graph.densityAUC;
if isempty(G) || height(G) == 0
    error('run_group_inference:badGraphResults', 'graph.densityAUC is empty.');
end
required = [{'recording','condition','measure','band'}, scfg.graph.metrics];
for k = 1:numel(required)
    if ~ismember(required{k}, G.Properties.VariableNames)
        error('run_group_inference:badGraphResults', ...
              'graph.densityAUC lacks column %s.', required{k});
    end
end

bands = choose_labels(unique_text(G.band), scfg.graph.bands);
rows = struct([]);
skips = struct([]);

for c = 1:numel(scfg.contrasts)
    contrast = scfg.contrasts(c);
    for b = 1:numel(bands)
        band = bands{b};
        for m = 1:numel(scfg.graph.metrics)
            metric = scfg.graph.metrics{m};
            [values, ids, reason] = graph_contrast_values(G, contrast, ...
                scfg.graph.measure, band, metric);
            if numel(values) < scfg.graph.minSubjects
                skips = add_skip(skips, 'graph', contrast.name, band, metric, ...
                    sprintf('%d complete recording(s); minimum is %d. %s', ...
                    numel(values), scfg.graph.minSubjects, reason));
                continue;
            end
            test = paired_signflip_test(values, scfg.graph.nPermutations);
            r.analysis = 'graph';
            r.contrast = contrast.name;
            r.description = contrast.description;
            r.measure = scfg.graph.measure;
            r.band = band;
            r.metric = metric;
            r.nSubjects = test.n;
            r.recordings = strjoin(ids, ';');
            r.meanContrast = test.mean;
            r.medianContrast = test.median;
            r.sdContrast = test.sd;
            r.cohenDz = test.dz;
            r.tObserved = test.tObserved;
            r.pPermutation = test.pPermutation;
            r.nPermutations = test.nPermutations;
            r.exactPermutation = test.exact;
            r.qFDR = NaN;
            r.significantFDR = false;
            rows = append_struct(rows, r);
        end
    end
end

T = struct_table(rows);
if isempty(T) || height(T) == 0
    return;
end

if strcmp(scfg.graph.fdrScope, 'all')
    [q, reject] = fdr_bh(T.pPermutation, scfg.graph.fdrQ);
    T.qFDR = q;
    T.significantFDR = reject;
else
    contrasts = unique_text(T.contrast);
    for c = 1:numel(contrasts)
        idx = text_equal(T.contrast, contrasts{c});
        [q, reject] = fdr_bh(T.pPermutation(idx), scfg.graph.fdrQ);
        T.qFDR(idx) = q;
        T.significantFDR(idx) = reject;
    end
end
end

function [values, ids, reason] = graph_contrast_values(G, contrast, measure, band, metric)
idxBase = text_equal(G.measure, measure) & text_equal(G.band, band);
allIds = unique_text(G.recording(idxBase));
values = [];
ids = {};
missingCount = 0;
duplicateCount = 0;
for s = 1:numel(allIds)
    id = allIds{s};
    vals = nan(1, numel(contrast.conditions));
    ok = true;
    for k = 1:numel(contrast.conditions)
        hit = idxBase & text_equal(G.recording, id) & ...
              text_equal(G.condition, contrast.conditions{k});
        nHit = sum(hit);
        if nHit ~= 1
            ok = false;
            if nHit == 0, missingCount = missingCount + 1; else, duplicateCount = duplicateCount + 1; end
            break;
        end
        v = G.(metric)(hit);
        if ~isfinite(v)
            ok = false;
            missingCount = missingCount + 1;
            break;
        end
        vals(k) = v;
    end
    if ok
        values(end + 1, 1) = sum(vals .* contrast.coefficients); %#ok<AGROW>
        ids{end + 1, 1} = id; %#ok<AGROW>
    end
end
reason = sprintf('incomplete=%d duplicate=%d', missingCount, duplicateCount);
end

% =========================================================================

function [nbsStruct, skips] = run_nbs_family(cfg, scfg)
subjectDir = fullfile(cfg.paths.derivatives, 'subjects');
listing = dir(fullfile(subjectDir, '*.mat'));
if isempty(listing)
    error('run_group_inference:noSubjects', 'No core subject files found in %s.', subjectDir);
end
[~, order] = sort({listing.name}); listing = listing(order);

subjects = cell(numel(listing),1);
for k = 1:numel(listing)
    loaded = load(fullfile(subjectDir, listing(k).name), 'result');
    if ~isfield(loaded, 'result')
        error('run_group_inference:badSubjectFile', '%s has no result struct.', listing(k).name);
    end
    subjects{k} = loaded.result;
end

% Channel labels and band names come from the first usable connectivity record.
[channelLabels, coreBands] = canonical_conn_metadata(subjects, scfg.nbs.measure);
bands = choose_labels(coreBands, scfg.nbs.bands);
bandIdx = zeros(1, numel(bands));
for b = 1:numel(bands)
    bandIdx(b) = find(strcmp(coreBands, bands{b}), 1);
end

opts.primaryThresholdT = scfg.nbs.primaryThresholdT;
opts.nPermutations = scfg.nbs.nPermutations;
opts.alpha = scfg.nbs.alpha;
opts.tail = scfg.nbs.tail;
opts.componentStatistic = scfg.nbs.componentStatistic;
opts.correctAcrossBands = scfg.nbs.correctAcrossBands;

componentRows = struct([]);
edgeRows = struct([]);
testRows = struct([]);
inclusionRows = struct([]);
skips = struct([]);
contrastOutputs = cell(1, numel(scfg.contrasts));

for c = 1:numel(scfg.contrasts)
    contrast = scfg.contrasts(c);
    [D, ids, inclusion] = build_nbs_diff(subjects, contrast, scfg.nbs.measure, ...
                                         channelLabels, coreBands, bandIdx);
    inclusionRows = append_many(inclusionRows, inclusion);
    if numel(ids) < scfg.nbs.minSubjects
        skips = add_skip(skips, 'nbs', contrast.name, '', scfg.nbs.measure, ...
            sprintf('%d complete recording(s); minimum is %d.', ...
                    numel(ids), scfg.nbs.minSubjects));
        continue;
    end

    out = nbs_signflip(D, channelLabels, bands, opts);
    out.recordings = ids;
    out.contrastName = contrast.name;
    contrastOutputs{c} = out;

    tr.analysis = 'nbs';
    tr.contrast = contrast.name;
    tr.description = contrast.description;
    tr.measure = scfg.nbs.measure;
    tr.nSubjects = numel(ids);
    tr.recordings = strjoin(ids, ';');
    tr.bands = strjoin(bands, ';');
    tr.thresholdT = scfg.nbs.primaryThresholdT;
    tr.tail = scfg.nbs.tail;
    tr.componentStatistic = scfg.nbs.componentStatistic;
    tr.nPermutations = scfg.nbs.nPermutations;
    tr.correctAcrossBands = scfg.nbs.correctAcrossBands;
    tr.nObservedComponents = numel(out.components);
    tr.minPFWE_withinContrast = NaN;
    if ~isempty(out.components)
        tr.minPFWE_withinContrast = min([out.components.pFWE_withinContrast]);
    end
    testRows = append_struct(testRows, tr);
end

% Correction across contrasts. Each component p-value already covers
% edges, both signs and the requested bands within its contrast;
% Bonferroni over the contrasts actually tested handles the rest.
nTestedContrasts = sum(~cellfun(@isempty, contrastOutputs));
for c = 1:numel(contrastOutputs)
    out = contrastOutputs{c};
    if isempty(out), continue; end
    contrast = scfg.contrasts(c);
    for k = 1:numel(out.components)
        comp = out.components(k);
        pGlobal = comp.pFWE_withinContrast;
        if scfg.nbs.correctAcrossContrasts
            pGlobal = min(1, pGlobal * nTestedContrasts);
        end
        cr.analysis = 'nbs';
        cr.contrast = contrast.name;
        cr.measure = scfg.nbs.measure;
        cr.band = comp.band;
        cr.componentId = comp.componentId;
        cr.sign = comp.sign;
        cr.statistic = comp.statistic;
        cr.nNodes = comp.nNodes;
        cr.nEdges = comp.nEdges;
        cr.pFWE_withinContrast = comp.pFWE_withinContrast;
        cr.pFWE_global = pGlobal;
        cr.significant = pGlobal <= scfg.nbs.alpha;
        componentRows = append_struct(componentRows, cr);

        for e = 1:comp.nEdges
            er.analysis = 'nbs';
            er.contrast = contrast.name;
            er.measure = scfg.nbs.measure;
            er.band = comp.band;
            er.componentId = comp.componentId;
            er.sign = comp.sign;
            er.node1 = channelLabels{comp.edgeI(e)};
            er.node2 = channelLabels{comp.edgeJ(e)};
            er.tObserved = comp.edgeT(e);
            er.pFWE_global = pGlobal;
            edgeRows = append_struct(edgeRows, er);
        end
    end
end

nbsStruct.tests = struct_table(testRows);
nbsStruct.components = struct_table(componentRows);
nbsStruct.edges = struct_table(edgeRows);
nbsStruct.inclusion = struct_table(inclusionRows);
nbsStruct.raw = contrastOutputs;
end

function [D, ids, inclusionRows] = build_nbs_diff(subjects, contrast, measure, ...
                                                  channelLabels, coreBands, bandIdx)
D = [];
ids = {};
inclusionRows = struct([]);
for s = 1:numel(subjects)
    result = subjects{s};
    ir.recording = result.id;
    ir.contrast = contrast.name;
    ir.included = false;
    ir.reason = '';

    if ~isfield(result, 'qc') || ~isfield(result.qc, 'include') || ~result.qc.include
        ir.reason = 'core QC excluded recording';
        if isfield(result, 'qc') && isfield(result.qc, 'reasons') && ~isempty(result.qc.reasons)
            ir.reason = sprintf('%s: %s', ir.reason, strjoin(result.qc.reasons, '; '));
        end
        inclusionRows = append_struct(inclusionRows, ir);
        continue;
    end
    if ~isfield(result, 'conn') || isempty(result.conn)
        ir.reason = 'core connectivity unavailable';
        inclusionRows = append_struct(inclusionRows, ir);
        continue;
    end
    if ~isequal(result.conn.channelLabels(:), channelLabels(:)) || ...
       ~isequal(result.conn.bandNames(:), coreBands(:))
        error('run_group_inference:metadataMismatch', ...
              '%s channel/band labels do not match the canonical ordering.', result.id);
    end

    mats = cell(1, numel(contrast.conditions));
    ok = true;
    for k = 1:numel(contrast.conditions)
        hit = find(strcmp({result.conn.results.label}, contrast.conditions{k}), 1);
        if isempty(hit) || result.conn.results(hit).skipped
            ok = false;
            ir.reason = sprintf('condition unavailable: %s', contrast.conditions{k});
            break;
        end
        entry = result.conn.results(hit);
        if ~isfield(entry, measure) || isempty(entry.(measure))
            ok = false;
            ir.reason = sprintf('measure %s unavailable for %s', measure, contrast.conditions{k});
            break;
        end
        M = entry.(measure);
        if size(M,1) ~= numel(channelLabels) || size(M,2) ~= numel(channelLabels) ...
                || size(M,3) ~= numel(coreBands)
            error('run_group_inference:matrixSizeMismatch', ...
                  '%s %s %s has unexpected dimensions.', ...
                  result.id, contrast.conditions{k}, measure);
        end
        M = M(:, :, bandIdx);
        if any(~isfinite(M(:)))
            ok = false;
            ir.reason = sprintf('nonfinite matrix: %s', contrast.conditions{k});
            break;
        end
        mats{k} = double(M);
    end
    if ~ok
        inclusionRows = append_struct(inclusionRows, ir);
        continue;
    end

    C = zeros(size(mats{1}));
    for k = 1:numel(mats)
        C = C + contrast.coefficients(k) .* mats{k};
    end
    % Numerical hygiene only: core matrices are already symmetric/zero-diagonal.
    for b = 1:size(C,3)
        W = (C(:,:,b) + C(:,:,b)') / 2;
        W(1:(size(W,1)+1):end) = 0;
        C(:,:,b) = W;
    end
    D(end + 1, :, :, :) = C; %#ok<AGROW>
    ids{end + 1, 1} = result.id; %#ok<AGROW>
    ir.included = true;
    ir.reason = '';
    inclusionRows = append_struct(inclusionRows, ir);
end
end

function [channelLabels, bandNames] = canonical_conn_metadata(subjects, measure)
channelLabels = {};
bandNames = {};
for k = 1:numel(subjects)
    r = subjects{k};
    if isfield(r, 'conn') && ~isempty(r.conn) && isfield(r.conn, 'measures') ...
            && any(strcmp(r.conn.measures, measure))
        channelLabels = r.conn.channelLabels;
        bandNames = r.conn.bandNames;
        return;
    end
end
error('run_group_inference:noMeasure', 'No subject contains connectivity measure %s.', measure);
end

% =========================================================================

function validate_config(scfg)
required = {'contrasts','graph','nbs','rngSeed','overwrite','verbose'};
for k = 1:numel(required)
    if ~isfield(scfg, required{k})
        error('run_group_inference:badConfig', 'Missing cfg.stats.%s.', required{k});
    end
end
if isempty(scfg.contrasts)
    error('run_group_inference:badConfig', 'At least one configured contrast is required.');
end
for c = 1:numel(scfg.contrasts)
    x = scfg.contrasts(c);
    if numel(x.conditions) ~= numel(x.coefficients) || abs(sum(x.coefficients)) > 1e-12
        error('run_group_inference:badConfig', ...
              'Contrast %s must have matching condition/coefficient counts and coefficients summing to zero.', x.name);
    end
end
if ~any(strcmp(scfg.graph.fdrScope, {'all','contrast'}))
    error('run_group_inference:badConfig', 'cfg.stats.graph.fdrScope must be all or contrast.');
end
end

function labels = choose_labels(available, requested)
available = cellstrish(available);
if isempty(requested)
    labels = available(:)';
    return;
end
labels = requested(:)';
for k = 1:numel(labels)
    if ~any(strcmp(available, labels{k}))
        error('run_group_inference:unknownBand', 'Requested band %s is unavailable.', labels{k});
    end
end
end

function tf = text_equal(values, target)
if iscell(values)
    tf = strcmp(values, target);
elseif isstring(values)
    tf = values == string(target);
elseif ischar(values)
    if size(values,1) == 1
        tf = strcmp(values, target);
    else
        tf = strcmp(cellstr(values), target);
    end
elseif iscategorical(values)
    tf = strcmp(cellstr(values), target);
else
    error('run_group_inference:textType', 'Unsupported text column type %s.', class(values));
end
tf = tf(:);
end

function out = unique_text(values)
out = unique(cellstrish(values), 'stable');
out = out(:)';
end

function out = cellstrish(values)
if iscell(values)
    out = values;
elseif isstring(values)
    out = cellstr(values);
elseif ischar(values)
    out = cellstr(values);
elseif iscategorical(values)
    out = cellstr(values);
else
    error('run_group_inference:textType', 'Unsupported text type %s.', class(values));
end
out = out(:);
end

function rows = add_skip(rows, analysis, contrast, band, endpoint, reason)
r.analysis = analysis;
r.contrast = contrast;
r.band = band;
r.endpoint = endpoint;
r.reason = reason;
rows = append_struct(rows, r);
end

function rows = append_many(rows, more)
if isempty(more), return; end
if isempty(rows), rows = more; else, rows = [rows more]; end %#ok<AGROW>
end

function rows = append_struct(rows, row)
if isempty(rows), rows = row; else, rows(end + 1) = row; end %#ok<AGROW>
end

function T = struct_table(rows)
if isempty(rows), T = table(); else, T = struct2table(rows, 'AsArray', true); end
end

function write_current_table(T, filename)
% An empty current table has no CSV, including after an explicit overwrite.
if ~isempty(T) && height(T) > 0
    writetable(T, filename);
elseif isfile(filename)
    delete(filename);
end
end
