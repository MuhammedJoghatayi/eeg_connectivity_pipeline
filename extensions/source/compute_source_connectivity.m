function conn = compute_source_connectivity(data, labels, scfg)
%COMPUTE_SOURCE_CONNECTIVITY Connectivity among source-space ROI time series.
%
%   conn = compute_source_connectivity(data, labels, scfg)
%
% DATA is a FieldTrip raw-like structure containing ROI virtual channels.
% LABELS contains .condition and optional .transition, one entry per epoch.

require_function('ft_freqanalysis');
require_function('ft_connectivityanalysis');
require_function('ft_selectdata');

if ~isfield(labels, 'condition') || numel(labels.condition) ~= numel(data.trial)
    error('compute_source_connectivity:badLabels', ...
          'labels.condition must contain one entry per trial.');
end
if ~isfield(labels, 'transition') || isempty(labels.transition)
    labels.transition = repmat({''}, numel(labels.condition), 1);
end
if numel(labels.transition) ~= numel(data.trial)
    error('compute_source_connectivity:badLabels', ...
          'labels.transition must contain one entry per trial.');
end

measures = lower(scfg.measures);
methodOf = struct('dwpli','wpli_debiased','plv','plv','coh','coh');
fieldOf = struct('dwpli','wpli_debiasedspctrm','plv','plvspctrm','coh','cohspctrm');
for m = 1:numel(measures)
    if ~isfield(methodOf, measures{m})
        error('compute_source_connectivity:unknownMeasure', ...
              'Unknown source connectivity measure: %s', measures{m});
    end
end

bandNames = {scfg.bands.name};
bandRanges = {scfg.bands.range};
allBands = cat(1, bandRanges{:});
foilim = [min(allBands(:,1)), max(allBands(:,2))];

if isempty(scfg.conditions)
    conditionList = unique([labels.condition(:); labels.transition(:)]);
    conditionList = conditionList(~cellfun(@isempty, conditionList));
else
    conditionList = scfg.conditions(:);
end

conn.roiLabels = data.label;
conn.bandNames = bandNames;
conn.measures = measures;
conn.results = struct('label', {}, 'nTrials', {}, 'skipped', {}, 'reason', {});
collected = {};

for c = 1:numel(conditionList)
    label = char(conditionList{c});
    idx = find(strcmp(labels.condition, label) | strcmp(labels.transition, label));
    entry = struct();
    entry.label = label;
    entry.nTrials = numel(idx);
    entry.reason = '';

    if entry.nTrials < scfg.minTrialsPerCondition
        entry.skipped = true;
        entry.reason = sprintf('%d epochs is below cfg.connectivity.minTrials (%d)', ...
                               entry.nTrials, scfg.minTrialsPerCondition);
        for m = 1:numel(measures)
            entry.(measures{m}) = [];
        end
        collected{end+1} = entry; %#ok<AGROW>
        continue;
    end
    entry.skipped = false;

    cfg = [];
    cfg.trials = idx;
    selected = ft_selectdata(cfg, data);

    cfg = [];
    cfg.method = 'mtmfft';
    cfg.output = 'fourier';
    cfg.taper = 'hanning';
    cfg.foilim = foilim;
    cfg.keeptrials = 'yes';
    cfg.pad = 'nextpow2';
    freq = ft_freqanalysis(cfg, selected);

    for m = 1:numel(measures)
        measure = measures{m};
        ccfg = [];
        ccfg.method = methodOf.(measure);
        result = ft_connectivityanalysis(ccfg, freq);
        entry.(measure) = collapse_bands(result.(fieldOf.(measure)), freq.freq, bandRanges);
    end
    collected{end+1} = entry; %#ok<AGROW>
end

if ~isempty(collected)
    conn.results = [collected{:}];
end

end

function banded = collapse_bands(spectrum, frequencies, ranges)
n = size(spectrum, 1);
banded = nan(n, n, numel(ranges));
for b = 1:numel(ranges)
    range = ranges{b};
    bins = frequencies >= range(1) & frequencies <= range(2);
    if ~any(bins)
        error('compute_source_connectivity:emptyBand', ...
              'Band %g-%g Hz contains no frequency bin at this resolution.', range(1), range(2));
    end
    M = mean(real(spectrum(:,:,bins)), 3);
    M = (M + M') / 2;
    M(1:(n+1):end) = 0;
    banded(:,:,b) = M;
end
end

function require_function(name)
if exist(name, 'file') ~= 2 && exist(name, 'builtin') ~= 5
    error('compute_source_connectivity:missingDependency', ...
          'FieldTrip function "%s" is not available.', name);
end
end
