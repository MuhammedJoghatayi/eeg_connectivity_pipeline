function conn = compute_connectivity(cfg, EEG, labels)
%COMPUTE_CONNECTIVITY Sensor-space connectivity per condition, with FieldTrip.
%
%   conn = compute_connectivity(cfg, EEG)
%   conn = compute_connectivity(cfg, EEG, labels)
%
% LABELS is optional (the default is the per-epoch condition labels from
% clean_and_epoch). Passing them in lets the tests use a small hand-built
% dataset.
%
% Returns
%   conn.channelLabels, conn.bandNames, conn.measures
%   conn.results(k).label     condition label
%   conn.results(k).nTrials   epochs entering the estimate
%   conn.results(k).skipped   true when below cfg.connectivity.minTrials
%   conn.results(k).dwpli     nChannels x nChannels x nBands
%   conn.results(k).plv, .coh  likewise, when requested
%
% Measures
%   'dwpli' is FieldTrip's debiased estimator of squared wPLI, returned
%   as is (no square root or rescaling). It's the primary measure: it
%   ignores zero-lag contributions to the cross-spectrum, so it's less
%   sensitive to the instantaneous mixing caused by volume conduction at
%   the scalp.
%   PLV and coherence keep zero-lag coupling. They're reported alongside
%   because the three respond to different things; none of them detects
%   volume conduction on its own.
%
% Each estimate is computed per frequency bin across trials, then averaged
% over the bins in a band. Bins aren't pooled as extra observations.

measures = lower(cfg.connectivity.measures);
methodOf = struct('dwpli', 'wpli_debiased', 'plv', 'plv', 'coh', 'coh');
fieldOf  = struct('dwpli', 'wpli_debiasedspctrm', 'plv', 'plvspctrm', 'coh', 'cohspctrm');
for m = 1:numel(measures)
    if ~isfield(methodOf, measures{m})
        error('compute_connectivity:unknownMeasure', ...
              ['Unknown measure "%s". This core pipeline computes dwpli, plv ' ...
               'and coh; power-envelope correlation, mutual information and PAC ' ...
               'are not core measures. Graph metrics are computed downstream ' ...
               'by the optional BCT extension.'], measures{m});
    end
end

require_function('ft_freqanalysis',        'FieldTrip');
require_function('ft_connectivityanalysis', 'FieldTrip');
require_function('ft_selectdata',          'FieldTrip');

if nargin < 3 || isempty(labels)
    if ~isfield(EEG, 'etc') || ~isfield(EEG.etc, 'pipeline') || ...
            ~isfield(EEG.etc.pipeline, 'epochCondition')
        error('compute_connectivity:noLabels', ...
              ['This dataset carries no per-epoch condition labels. Run ' ...
               'clean_and_epoch first, or pass them as the third argument.']);
    end
    labels.condition  = EEG.etc.pipeline.epochCondition;
    labels.transition = EEG.etc.pipeline.epochTransition;
end
if ~isfield(labels, 'transition') || isempty(labels.transition)
    labels.transition = repmat({''}, numel(labels.condition), 1);
end

data = to_fieldtrip(EEG);

bandNames  = {cfg.connectivity.bands.name};
bandRanges = {cfg.connectivity.bands.range};
allBands   = cat(1, bandRanges{:});
foilim     = [min(allBands(:, 1)), max(allBands(:, 2))];

conditionList = unique([labels.condition(:); labels.transition(:)]);
conditionList = conditionList(~cellfun(@isempty, conditionList));

conn.channelLabels = data.label;
conn.bandNames     = bandNames;
conn.measures      = measures;
conn.windowSec     = cfg.connectivity.windowSec;
% Collect entries in a cell and concatenate at the end. Every entry gets
% the same fields in the same order, so the struct array works even when
% the first condition is skipped.
collected = {};

for c = 1:numel(conditionList)
    label = conditionList{c};
    trialIdx = find(strcmp(labels.condition, label) | strcmp(labels.transition, label));

    entry.label   = label;
    entry.nTrials = numel(trialIdx);
    entry.reason  = '';

    if entry.nTrials < cfg.connectivity.minTrials
        entry.skipped = true;
        entry.reason  = sprintf('%d epochs is below cfg.connectivity.minTrials (%d)', ...
                                entry.nTrials, cfg.connectivity.minTrials);
        for m = 1:numel(measures)
            entry.(measures{m}) = [];
        end
        collected{end + 1} = entry; %#ok<AGROW>

        if cfg.verbose
            fprintf('    %-26s skipped (%s)\n', label, entry.reason);
        end
        continue;
    end
    entry.skipped = false;

    selection = [];
    selection.trials  = trialIdx;
    selection.latency = cfg.connectivity.windowSec;
    selected = ft_selectdata(selection, data);

    spectral = [];
    spectral.method     = 'mtmfft';
    spectral.output     = 'fourier';
    spectral.taper      = 'hanning';
    spectral.foilim     = foilim;
    spectral.pad        = 'nextpow2';
    spectral.keeptrials = 'yes';
    freq = ft_freqanalysis(spectral, selected);

    for m = 1:numel(measures)
        measure = measures{m};
        connectivity = [];
        connectivity.method = methodOf.(measure);
        result = ft_connectivityanalysis(connectivity, freq);
        entry.(measure) = collapse_bands(result.(fieldOf.(measure)), ...
                                         freq.freq, bandRanges);
    end

    collected{end + 1} = entry; %#ok<AGROW>

    if cfg.verbose
        fprintf('    %-26s %d epochs\n', label, entry.nTrials);
    end
end

if isempty(collected)
    conn.results = struct('label', {}, 'nTrials', {}, 'skipped', {}, 'reason', {});
else
    conn.results = [collected{:}];
end

end

% =========================================================================

function data = to_fieldtrip(EEG)
% Wrap the epoched EEGLAB data in a FieldTrip raw structure.
%
% Built by hand instead of eeglab2fieldtrip: FieldTrip only needs three
% fields here, and tests can pass a minimal struct.

if ndims(EEG.data) ~= 3
    error('compute_connectivity:notEpoched', ...
          'Connectivity is computed on epoched data; this dataset is continuous.');
end

[nChannels, ~, nTrials] = size(EEG.data);

if isfield(EEG, 'chanlocs') && numel(EEG.chanlocs) == nChannels
    label = {EEG.chanlocs.labels}';
else
    label = arrayfun(@(k) sprintf('E%d', k), (1:nChannels)', 'UniformOutput', false);
end

data.label   = label;
data.fsample = EEG.srate;
data.trial   = cell(1, nTrials);
data.time    = cell(1, nTrials);

timeSec = EEG.times(:)' / 1000;   % EEGLAB stores epoch times in milliseconds
for k = 1:nTrials
    data.trial{k} = double(EEG.data(:, :, k));
    data.time{k}  = timeSec;
end

end

% -------------------------------------------------------------------------

function banded = collapse_bands(spectrum, frequencies, bandRanges)
% Average a channel x channel x frequency array within each band.

nChannels = size(spectrum, 1);
banded = nan(nChannels, nChannels, numel(bandRanges));

for b = 1:numel(bandRanges)
    range = bandRanges{b};
    bins = frequencies >= range(1) & frequencies <= range(2);
    if ~any(bins)
        error('compute_connectivity:emptyBand', ...
              ['Band %g-%g Hz contains no frequency bin at this resolution; ' ...
               'the analysis window is too short for it.'], range(1), range(2));
    end
    matrix = mean(real(spectrum(:, :, bins)), 3);
    matrix = (matrix + matrix') / 2;
    matrix(1:(nChannels + 1):end) = 0;
    banded(:, :, b) = matrix;
end

end

% -------------------------------------------------------------------------

function require_function(name, owner)

if exist(name, 'file') ~= 2 && exist(name, 'builtin') ~= 5
    error('compute_connectivity:missingDependency', ...
          '%s is required (function "%s") but was not found on the MATLAB path.', ...
          owner, name);
end

end
