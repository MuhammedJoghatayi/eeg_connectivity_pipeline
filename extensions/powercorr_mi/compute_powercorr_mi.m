function conn = compute_powercorr_mi(EEG, labels, ccfg)
%COMPUTE_POWERCORR_MI Power-envelope correlation + mutual information.
%
%   conn = compute_powercorr_mi(EEG, labels, ccfg)
%
% EEG is an epoched EEGLAB-like struct with data, srate, times and chanlocs.
% LABELS contains .condition and optional .transition, one value per epoch.
%
% PowerCorr:
%   per-epoch band-pass of the whole epoch -> Hilbert analytic amplitude ->
%   log power -> edge trim and analysis window -> pool retained samples
%   across epochs -> Pearson correlation.
%
% MI:
%   per-epoch band-pass of the whole epoch -> edge trim and analysis window ->
%   pool retained samples across epochs -> equiprobable-bin MI with
%   Miller-Madow correction (default).
%
% ccfg.windowSec ([start end] seconds, or [] for the whole epoch) is applied
% after filtering, so the samples outside it serve as filter padding.
%
% Both are secondary sensor measures. They keep zero-lag dependence, so
% instantaneous mixing and the common reference still affect them.

validate_inputs(EEG, labels, ccfg);
labels = normalize_labels(labels, size(EEG.data,3));
require_function('bandpass', 'Signal Processing Toolbox');
require_function('hilbert', 'Signal Processing Toolbox');

chanLabels = channel_labels(EEG);
bandNames = {ccfg.bands.name};
conditionList = unique([labels.condition(:); labels.transition(:)]);
conditionList = conditionList(~cellfun(@isempty, conditionList));

conn.channelLabels = chanLabels(:);
conn.bandNames = bandNames;
conn.measures = enabled_measures(ccfg);
conn.windowSec = ccfg.windowSec;
conn.estimator.powercorr = struct( ...
    'transform', ccfg.powercorr.transform, ...
    'edgeTrimSec', ccfg.powercorr.edgeTrimSec, ...
    'description', 'Pearson correlation of pooled within-epoch log-power envelopes');
conn.estimator.mi = struct( ...
    'nBins', ccfg.mi.nBins, ...
    'biasCorrection', ccfg.mi.biasCorrection, ...
    'edgeTrimSec', ccfg.mi.edgeTrimSec, ...
    'description', 'Equiprobable-bin MI of pooled band-limited samples');

collected = cell(1, numel(conditionList));
for c = 1:numel(conditionList)
    label = conditionList{c};
    trialIdx = find(strcmp(labels.condition, label) | strcmp(labels.transition, label));
    entry = init_entry(label, numel(trialIdx), conn.measures);

    if entry.nTrials < ccfg.minTrialsPerCondition
        entry.skipped = true;
        entry.reason = sprintf('%d epochs is below cfg.connectivity.minTrials (%d)', ...
                               entry.nTrials, ccfg.minTrialsPerCondition);
        collected{c} = entry;
        if ccfg.verbose
            fprintf('    %-26s skipped (%s)\n', label, entry.reason);
        end
        continue;
    end

    X = double(EEG.data(:,:,trialIdx));
    inWindow = window_mask(EEG.times, ccfg.windowSec);
    fs = double(EEG.srate);
    nChan = size(X,1);
    nBands = numel(ccfg.bands);

    if ccfg.powercorr.enabled
        entry.powercorr = nan(nChan, nChan, nBands);
    end
    if ccfg.mi.enabled
        entry.mi = nan(nChan, nChan, nBands);
        entry.miRaw = nan(nChan, nChan, nBands);
        entry.miBias = nan(nChan, nChan, nBands);
    end
    entry.nSamplesPerBand = zeros(1,nBands);

    for b = 1:nBands
        range = ccfg.bands(b).range;
        bp = filter_trials(X, fs, range);

        sampleCounts = [];
        if ccfg.powercorr.enabled
            keepPC = trim_indices(size(bp,2), fs, ccfg.powercorr.edgeTrimSec, inWindow);
            sampleCounts(end+1) = numel(keepPC) * size(bp,3); %#ok<AGROW>
            P = power_envelope_samples(bp, ccfg.powercorr.transform, keepPC);
            C = corrcoef(P');
            C = sanitize_symmetric(C, false);
            entry.powercorr(:,:,b) = C;
        end

        if ccfg.mi.enabled
            keepMI = trim_indices(size(bp,2), fs, ccfg.mi.edgeTrimSec, inWindow);
            bpMI = bp(:,keepMI,:);
            sampleCounts(end+1) = size(bpMI,2) * size(bpMI,3); %#ok<AGROW>
            S = reshape(bpMI, nChan, []);
            [M, Mraw, Mbias] = mi_matrix(S, ccfg.mi);
            entry.mi(:,:,b) = M;
            entry.miRaw(:,:,b) = Mraw;
            entry.miBias(:,:,b) = Mbias;
        end
        entry.nSamplesPerBand(b) = min(sampleCounts);
    end

    collected{c} = entry;
    if ccfg.verbose
        fprintf('    %-26s %d epochs\n', label, entry.nTrials);
    end
end

if isempty(collected)
    conn.results = struct('label',{},'nTrials',{},'skipped',{},'reason',{});
else
    conn.results = [collected{:}];
end

end

% =========================================================================
function entry = init_entry(label, nTrials, measures)
entry.label = label;
entry.nTrials = nTrials;
entry.skipped = false;
entry.reason = '';
entry.nSamplesPerBand = [];
for k = 1:numel(measures)
    switch measures{k}
        case 'powercorr'
            entry.powercorr = [];
        case 'mi'
            entry.mi = [];
            entry.miRaw = [];
            entry.miBias = [];
    end
end
end

function measures = enabled_measures(ccfg)
measures = {};
if ccfg.powercorr.enabled, measures{end+1} = 'powercorr'; end %#ok<AGROW>
if ccfg.mi.enabled, measures{end+1} = 'mi'; end %#ok<AGROW>
if isempty(measures)
    error('compute_powercorr_mi:noMeasures', ...
          'At least one of powercorr or mi must be enabled.');
end
end

function mask = window_mask(timesMs, windowSec)
t = double(timesMs(:))' / 1000;
if isempty(windowSec)
    mask = true(size(t));
    return;
end
if numel(windowSec) ~= 2 || windowSec(2) <= windowSec(1)
    error('compute_powercorr_mi:badWindow', 'The analysis window must be [start end] seconds.');
end
mask = t >= windowSec(1) & t <= windowSec(2);
if sum(mask) < 8
    error('compute_powercorr_mi:shortWindow', 'Selected window contains too few samples.');
end
end

function bp = filter_trials(X, fs, range)
if numel(range) ~= 2 || range(1) <= 0 || range(2) <= range(1) || range(2) >= fs/2
    error('compute_powercorr_mi:badBand', ...
          'Band [%g %g] Hz is invalid for fs=%g Hz.', range(1), range(2), fs);
end
bp = zeros(size(X));
for t = 1:size(X,3)
    bp(:,:,t) = bandpass(double(X(:,:,t))', range, fs)';
end
end

function keep = trim_indices(nSamples, fs, trimSec, inWindow)
% Samples inside the analysis window and away from the epoch edges, where
% the band-pass filter is unreliable.
nTrim = round(trimSec * fs);
interior = false(1, nSamples);
interior((1+nTrim):(nSamples-nTrim)) = true;
keep = find(interior & inWindow(:)');
if numel(keep) < 5
    error('compute_powercorr_mi:trimTooLarge', ...
          'Edge trimming and the analysis window leave fewer than 5 samples per epoch.');
end
end

function P = power_envelope_samples(bp, transform, keep)
% The Hilbert transform sees the whole filtered epoch; only KEEP samples are used.
[nChan,~,nTrials] = size(bp);
chunks = cell(1,nTrials);
for t = 1:nTrials
    analytic = hilbert(bp(:,:,t)')';
    amp = abs(analytic);
    switch lower(char(transform))
        case 'amplitude'
            v = amp;
        case 'power'
            v = amp.^2;
        case 'logpower'
            v = log(max(amp.^2, realmin('double')));
        otherwise
            error('compute_powercorr_mi:badEnvelopeTransform', ...
                  'Unknown powercorr transform: %s', char(transform));
    end
    chunks{t} = v(:, keep);
end
P = cat(2,chunks{:});
if size(P,1) ~= nChan
    error('compute_powercorr_mi:internalShape', 'Unexpected envelope shape.');
end
end

function [M, Mraw, Mbias] = mi_matrix(S, mcfg)
nChan = size(S,1);
M = zeros(nChan);
Mraw = zeros(nChan);
Mbias = zeros(nChan);
for i = 1:nChan-1
    for j = i+1:nChan
        est = estimate_binned_mi(S(i,:), S(j,:), mcfg.nBins, ...
                                 mcfg.biasCorrection, mcfg.clampNonnegative);
        M(i,j) = est.correctedBits; M(j,i) = est.correctedBits;
        Mraw(i,j) = est.rawBits; Mraw(j,i) = est.rawBits;
        Mbias(i,j) = est.biasBits; Mbias(j,i) = est.biasBits;
    end
end
end

function M = sanitize_symmetric(M, preserveDiag)
M = real((M + M')/2);
if ~preserveDiag
    M(1:size(M,1)+1:end) = 0;
end
end

function labels = normalize_labels(labels, nTrials)
if ~isstruct(labels) || ~isfield(labels,'condition')
    error('compute_powercorr_mi:noLabels','labels.condition is required.');
end
labels.condition = to_cellstr(labels.condition);
if numel(labels.condition) ~= nTrials
    error('compute_powercorr_mi:labelCount','One condition label per epoch is required.');
end
if ~isfield(labels,'transition') || isempty(labels.transition)
    labels.transition = repmat({''},nTrials,1);
else
    labels.transition = to_cellstr(labels.transition);
    if numel(labels.transition) ~= nTrials
        error('compute_powercorr_mi:labelCount','One transition label per epoch is required.');
    end
end
end

function c = to_cellstr(x)
if isstring(x), c = cellstr(x(:));
elseif iscell(x), c = x(:);
elseif ischar(x), c = cellstr(x); c = c(:);
else, error('compute_powercorr_mi:badLabels','Labels must be text.');
end
for k=1:numel(c)
    if isstring(c{k}), c{k}=char(c{k}); end
    if ~ischar(c{k}), error('compute_powercorr_mi:badLabels','Labels must be text.'); end
end
end

function labels = channel_labels(EEG)
if isfield(EEG,'chanlocs') && numel(EEG.chanlocs)==size(EEG.data,1) && isfield(EEG.chanlocs,'labels')
    labels = {EEG.chanlocs.labels}';
else
    labels = arrayfun(@(k)sprintf('E%d',k),(1:size(EEG.data,1))','UniformOutput',false);
end
end

function validate_inputs(EEG, labels, ccfg)
if ~isstruct(EEG) || ~isfield(EEG,'data') || ndims(EEG.data)~=3
    error('compute_powercorr_mi:notEpoched','EEG.data must be channels x samples x epochs.');
end
if ~isfield(EEG,'srate') || EEG.srate<=0 || ~isfield(EEG,'times') || numel(EEG.times)~=size(EEG.data,2)
    error('compute_powercorr_mi:badEEG','EEG.srate and one EEG.times value per sample are required.');
end
if ~isstruct(labels)
    error('compute_powercorr_mi:badLabels','labels must be a struct.');
end
required = {'bands','minTrialsPerCondition','powercorr','mi','verbose'};
for k=1:numel(required)
    if ~isfield(ccfg,required{k}), error('compute_powercorr_mi:badConfig','Missing setting %s.',required{k}); end
end
if isempty(ccfg.bands) || ~all(isfield(ccfg.bands,{'name','range'}))
    error('compute_powercorr_mi:badConfig','cfg.connectivity.bands needs name/range fields.');
end
if ccfg.minTrialsPerCondition < 1
    error('compute_powercorr_mi:badConfig','minTrialsPerCondition must be >=1.');
end
if ccfg.mi.enabled && (~isscalar(ccfg.mi.nBins) || ccfg.mi.nBins<2)
    error('compute_powercorr_mi:badConfig','cfg.powercorrMI.mi.nBins must be >=2.');
end
end

function require_function(name, owner)
if exist(name,'file')~=2 && exist(name,'builtin')~=5
    error('compute_powercorr_mi:missingDependency', ...
          '%s is required (function "%s") but was not found.',owner,name);
end
end
