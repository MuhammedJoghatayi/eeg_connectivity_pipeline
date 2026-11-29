function out = run_source_analysis(cfg, records, template)
%RUN_SOURCE_ANALYSIS Template-LCMV ROI connectivity extension.
%
%   out = run_source_analysis(cfg)
%   out = run_source_analysis(cfg, records)
%   out = run_source_analysis(cfg, records, template)
%
% Settings come from cfg.source. Bands, measures, the minimum epochs per
% condition and the analysis window come from cfg.connectivity, so source
% and sensor results line up; outputs go to <derivatives>/source. The
% spatial filter uses the whole epoch, connectivity only
% cfg.connectivity.windowSec. Existing outputs need cfg.overwrite = true.
% The leadfield is computed once per matched channel set, so recordings
% with the same montage share it.
%
% RECORDS defaults to the cleaned epochs saved by run_pipeline
% (load_epoch_records). If given, it is a struct array whose elements contain:
%   .id      recording identifier
%   .EEG     cleaned epoched EEGLAB-like dataset
%   .labels  struct with .condition and optional .transition
%
% Optional fields:
%   .include  upstream QC decision (default true)
%   .reason   text explaining upstream exclusion
%
% TEMPLATE is optional: pass custom geometry, or a small one in tests. It
% must contain headmodel, electrodes, sourcemodel, roiMask and roiLabels.
% Without it, FieldTrip's standard MNI templates are loaded.
%
% One common LCMV spatial filter is estimated from all retained epochs in each
% recording and applied to every condition. Source-space connectivity is then
% computed between atlas-defined ROI virtual channels.

if nargin < 3
    template = [];
end

scfg = cfg.source;
scfg.bands     = cfg.connectivity.bands;
scfg.measures  = cfg.connectivity.measures;
scfg.minTrialsPerCondition = cfg.connectivity.minTrials;
scfg.windowSec = cfg.connectivity.windowSec;
scfg.outputDir = fullfile(cfg.paths.derivatives, 'source');
scfg.overwrite = cfg.overwrite;
scfg.verbose   = cfg.verbose;
validate_config(scfg);
target = fullfile(scfg.outputDir, 'source_results.mat');
if isfile(target) && ~scfg.overwrite
    error('run_source_analysis:existingOutput', ...
          ['Output already exists: %s. Use a fresh derivatives directory, or ' ...
           'set cfg.overwrite = true to recompute. Rerun upstream stages first ' ...
           'if inputs or core settings changed.'], target);
end
if nargin < 2 || isempty(records)
    records = load_epoch_records(cfg);
end

require_function('ft_defaults');
require_function('ft_prepare_leadfield');
require_function('ft_timelockanalysis');
require_function('ft_sourceanalysis');
require_function('ft_selectdata');
ft_defaults;

if isempty(template)
    template = prepare_source_template(scfg);
else
    validate_template(template);
end

if ~isstruct(records) || isempty(records)
    error('run_source_analysis:noRecords', 'records must be a nonempty struct array.');
end

out = struct();
out.config = rmfield(scfg, 'outputDir');
out.matlabVersion = version;
out.recordings = struct('id', {}, 'nMatchedChannels', {}, 'matchedFraction', {}, ...
                        'diagnostics', {}, 'connectivity', {});
skippedRows = {};
summaryRows = {};
leadfieldKey = '';
leadfield = [];
nLeadfields = 0;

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
        skippedRows(end+1,:) = {id, 'upstream_qc', reason}; %#ok<AGROW>
        continue;
    end

    [data, elec, nMatched, fraction] = record_to_fieldtrip(rec.EEG, template.electrodes, scfg);
    if nMatched < scfg.minMatchedChannels || fraction < scfg.minMatchedFraction
        msg = sprintf('%d matched channels (%.1f%%); minimum=%d and %.1f%%', ...
                      nMatched, 100*fraction, scfg.minMatchedChannels, ...
                      100*scfg.minMatchedFraction);
        skippedRows(end+1,:) = {id, 'insufficient_template_channel_match', msg}; %#ok<AGROW>
        continue;
    end

    labels = rec.labels;
    labels.condition = to_cellstr(labels.condition);
    if ~isfield(labels, 'transition') || isempty(labels.transition)
        labels.transition = repmat({''}, numel(labels.condition), 1);
    else
        labels.transition = to_cellstr(labels.transition);
    end
    if numel(labels.condition) ~= numel(data.trial) || numel(labels.transition) ~= numel(data.trial)
        error('run_source_analysis:labelCountMismatch', ...
              '%s: epoch labels do not match the number of EEG trials.', id);
    end

    % Electrode positions come from the template, so the leadfield depends
    % only on which channels matched and in what order.
    key = strjoin(data.label(:)', '|');
    if ~strcmp(key, leadfieldKey)
        lcfg = [];
        lcfg.headmodel = template.headmodel;
        lcfg.elec = elec;
        lcfg.sourcemodel = template.sourcemodel;
        lcfg.channel = data.label;
        lcfg.normalize = scfg.leadfieldNormalize;
        leadfield = ft_prepare_leadfield(lcfg);
        leadfieldKey = key;
        nLeadfields = nLeadfields + 1;
    end

    tcfg = [];
    tcfg.covariance = 'yes';
    tcfg.covariancewindow = 'all';
    tcfg.channel = data.label;
    timelock = ft_timelockanalysis(tcfg, data);

    bcfg = [];
    bcfg.method = 'lcmv';
    bcfg.headmodel = template.headmodel;
    bcfg.sourcemodel = leadfield;
    bcfg.elec = elec;
    bcfg.channel = data.label;
    bcfg.lcmv.keepfilter = 'yes';
    bcfg.lcmv.lambda = scfg.lcmv.lambda;
    bcfg.lcmv.fixedori = yesno(scfg.lcmv.fixedori);
    source = ft_sourceanalysis(bcfg, timelock);
    filters = source_filters(source);

    [virtual, diagnostics] = extract_roi_virtual_channels( ...
        data, filters, template.roiMask, template.roiLabels);
    if ~isempty(scfg.windowSec)
        % Filter and ROI weights come from the whole epoch; connectivity is
        % restricted to the same window as the sensor analysis.
        selection = [];
        selection.latency = scfg.windowSec;
        virtual = ft_selectdata(selection, virtual);
    end
    conn = compute_source_connectivity(virtual, labels, scfg);

    idx = numel(out.recordings) + 1;
    out.recordings(idx).id = id;
    out.recordings(idx).nMatchedChannels = nMatched;
    out.recordings(idx).matchedFraction = fraction;
    out.recordings(idx).diagnostics = diagnostics;
    out.recordings(idx).connectivity = conn;

    summaryRows(end+1,:) = {id, nMatched, fraction, sum(diagnostics.validROI), ...
                            diagnostics.crossROICorrMean, diagnostics.crossROICorrMax}; %#ok<AGROW>

    if scfg.verbose
        fprintf('  %s: %d channels matched, %d ROI virtual channels, mean |r|=%.3f\n', ...
                id, nMatched, sum(diagnostics.validROI), diagnostics.crossROICorrMean);
    end
end

out.nLeadfieldsComputed = nLeadfields;
out.summary = make_summary(summaryRows);
out.skipped = make_skipped(skippedRows);
out.templateSummary = struct('roiLabels', {template.roiLabels}, ...
                             'roiSourceCounts', sum(template.roiMask, 2), ...
                             'nGridPoints', size(template.roiMask, 2));

if ~isfolder(scfg.outputDir), mkdir(scfg.outputDir); end
writetable(out.summary, fullfile(scfg.outputDir, 'source_summary.csv'));
writetable(out.skipped, fullfile(scfg.outputDir, 'source_skipped.csv'));
if height(out.skipped) > 0
    fprintf('source: %d recording(s) skipped; reasons in %s\n', ...
            height(out.skipped), fullfile(scfg.outputDir, 'source_skipped.csv'));
end
save(target, 'out', '-v7.3');
if scfg.verbose
    fprintf('Wrote source extension outputs to %s\n', scfg.outputDir);
end

end

function c = to_cellstr(x)
if iscell(x)
    c = x(:);
    if ~all(cellfun(@(v) ischar(v) || (isstring(v) && isscalar(v)), c))
        error('run_source_analysis:badLabels', 'Epoch labels must be text values.');
    end
    c = cellfun(@char, c, 'UniformOutput', false);
elseif isstring(x)
    c = cellstr(x(:));
elseif ischar(x)
    c = cellstr(x);
    c = c(:);
else
    error('run_source_analysis:badLabels', 'Epoch labels must be char, string or cellstr.');
end
end

function [data, elec, nMatched, fraction] = record_to_fieldtrip(EEG, templateElec, scfg)
if ~isfield(EEG, 'data') || ndims(EEG.data) ~= 3 || ~isfield(EEG, 'srate') || ~isfield(EEG, 'times')
    error('run_source_analysis:badEEG', ...
          'EEG must be epoched and contain data, srate and times.');
end
nChannels = size(EEG.data, 1);
if ~isfield(EEG, 'chanlocs') || numel(EEG.chanlocs) ~= nChannels
    error('run_source_analysis:noChannelLabels', ...
          'EEG.chanlocs with one label per channel is required for template matching.');
end
recordLabels = {EEG.chanlocs.labels}';
templateLabels = templateElec.label(:);
[tf, idxTemplate] = ismember(lower(string(recordLabels)), lower(string(templateLabels)));
keepRecord = find(tf);
idxTemplate = idxTemplate(tf);

% Guard against duplicated template matches.
if numel(unique(idxTemplate)) ~= numel(idxTemplate)
    error('run_source_analysis:duplicateChannels', ...
          'Multiple EEG channels map to the same template electrode label.');
end
nMatched = numel(keepRecord);
fraction = nMatched / nChannels;

canonicalLabels = templateLabels(idxTemplate);
X = double(EEG.data(keepRecord, :, :));
if scfg.enforceAverageReference && ~isempty(X)
    X = X - mean(X, 1);
end

data = struct();
data.label = canonicalLabels;
data.fsample = EEG.srate;
data.trial = cell(1, size(X, 3));
data.time = cell(1, size(X, 3));
timeSec = EEG.times(:)' / 1000;
for t = 1:size(X, 3)
    data.trial{t} = X(:,:,t);
    data.time{t} = timeSec;
end

elec = subset_electrodes(templateElec, idxTemplate);
end

function elec = subset_electrodes(src, idx)
elec = struct();
elec.label = src.label(idx);
elec.chanpos = src.chanpos(idx, :);
elec.elecpos = src.elecpos(idx, :);
if isfield(src, 'chantype') && numel(src.chantype) == numel(src.label)
    elec.chantype = src.chantype(idx);
end
if isfield(src, 'chanunit') && numel(src.chanunit) == numel(src.label)
    elec.chanunit = src.chanunit(idx);
end
for f = {'unit','coordsys','type'}
    if isfield(src, f{1})
        elec.(f{1}) = src.(f{1});
    end
end
end

function filters = source_filters(source)
if isfield(source, 'avg') && isfield(source.avg, 'filter')
    filters = source.avg.filter;
elseif isfield(source, 'filter')
    filters = source.filter;
else
    error('run_source_analysis:noFilters', ...
          'LCMV output did not contain retained spatial filters.');
end
end

function y = yesno(tf)
if tf, y = 'yes'; else, y = 'no'; end
end

function validate_config(scfg)
required = {'windowSec','enforceAverageReference','minMatchedChannels', ...
            'minMatchedFraction','leadfieldNormalize','lcmv','bands','measures', ...
            'minTrialsPerCondition','conditions','outputDir','overwrite','verbose'};
for k = 1:numel(required)
    if ~isfield(scfg, required{k})
        error('run_source_analysis:badConfig', 'Missing cfg.source.%s.', required{k});
    end
end
if scfg.minMatchedChannels < 2 || scfg.minMatchedFraction <= 0 || scfg.minMatchedFraction > 1
    error('run_source_analysis:badConfig', 'Invalid template channel-match thresholds.');
end
end

function validate_template(template)
for f = {'headmodel','electrodes','sourcemodel','roiMask','roiLabels'}
    if ~isfield(template, f{1})
        error('run_source_analysis:badTemplate', 'Template is missing field %s.', f{1});
    end
end
if size(template.roiMask,2) ~= size(template.sourcemodel.pos,1)
    error('run_source_analysis:badTemplate', 'roiMask/source-model dimensions do not match.');
end
end

function validate_record(rec, idx)
for f = {'id','EEG','labels'}
    if ~isfield(rec, f{1})
        error('run_source_analysis:badRecord', ...
              'records(%d) is missing field %s.', idx, f{1});
    end
end
end

function T = make_summary(rows)
names = {'recording','nMatchedChannels','matchedFraction','nValidROIs', ...
         'crossROICorrMean','crossROICorrMax'};
if isempty(rows)
    T = cell2table(cell(0,numel(names)), 'VariableNames', names);
else
    T = cell2table(rows, 'VariableNames', names);
end
end

function T = make_skipped(rows)
names = {'recording','code','reason'};
if isempty(rows)
    T = cell2table(cell(0,numel(names)), 'VariableNames', names);
else
    T = cell2table(rows, 'VariableNames', names);
end
end

function require_function(name)
if exist(name, 'file') ~= 2 && exist(name, 'builtin') ~= 5
    error('run_source_analysis:missingDependency', ...
          'FieldTrip function "%s" is not available.', name);
end
end
