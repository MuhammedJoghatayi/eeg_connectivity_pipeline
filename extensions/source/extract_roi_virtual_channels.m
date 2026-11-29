function [virtual, diagnostics] = extract_roi_virtual_channels(data, filters, roiMask, roiLabels)
%EXTRACT_ROI_VIRTUAL_CHANNELS Collapse beamformer grid signals to ROI signals.
%
%   [virtual, diagnostics] = extract_roi_virtual_channels(data, filters, roiMask, roiLabels)
%
% DATA is a FieldTrip raw-like structure. FILTERS is one beamformer filter per
% source-grid point. ROIMASK is nROI x nSource. A single fixed first-PC weight
% vector is estimated per ROI from all epochs concatenated and then applied to
% each epoch. Empty/nonfinite filters are ignored.

if ~isfield(data, 'trial') || isempty(data.trial) || ~isfield(data, 'time')
    error('extract_roi_virtual_channels:badData', 'data must contain trial and time fields.');
end
if size(roiMask, 2) ~= numel(filters)
    error('extract_roi_virtual_channels:shapeMismatch', ...
          'roiMask has %d source columns but %d filters were supplied.', ...
          size(roiMask, 2), numel(filters));
end
if numel(roiLabels) ~= size(roiMask, 1)
    error('extract_roi_virtual_channels:labelMismatch', ...
          'roiLabels must match the number of ROI rows in roiMask.');
end

nTrials = numel(data.trial);
nTime = size(data.trial{1}, 2);
nChannels = size(data.trial{1}, 1);
for t = 1:nTrials
    if size(data.trial{t}, 1) ~= nChannels || size(data.trial{t}, 2) ~= nTime
        error('extract_roi_virtual_channels:unequalTrials', ...
              'All trials must have equal channel and time dimensions.');
    end
end

nRoi = size(roiMask, 1);
validRoi = false(nRoi, 1);
weights = cell(nRoi, 1);
sourceIndices = cell(nRoi, 1);
pcVar = nan(nRoi, 1);

for r = 1:nRoi
    candidate = find(roiMask(r, :));
    usable = [];
    for j = 1:numel(candidate)
        W = filters{candidate(j)};
        if isempty(W) || any(~isfinite(W(:))) || size(W, 1) ~= 1 || size(W, 2) ~= nChannels
            continue;
        end
        usable(end+1) = candidate(j); %#ok<AGROW>
    end
    sourceIndices{r} = usable;
    if isempty(usable)
        continue;
    end
    validRoi(r) = true;

    if numel(usable) == 1
        weights{r} = 1;
        pcVar(r) = 100;
        continue;
    end

    X = zeros(numel(usable), nTime * nTrials);
    for t = 1:nTrials
        cols = (t-1)*nTime + (1:nTime);
        sensor = data.trial{t};
        for s = 1:numel(usable)
            X(s, cols) = filters{usable(s)} * sensor;
        end
    end
    X = X - mean(X, 2);
    [U, S, ~] = svd(X, 'econ');
    w = U(:, 1);
    [~, imax] = max(abs(w));
    if w(imax) < 0
        w = -w;
    end
    weights{r} = w';
    singular = diag(S);
    denom = sum(singular.^2);
    if denom > 0
        pcVar(r) = 100 * singular(1)^2 / denom;
    end
end

keep = find(validRoi);
if numel(keep) < 2
    error('extract_roi_virtual_channels:tooFewROIs', ...
          'Fewer than two ROIs have usable beamformer filters.');
end

virtual = struct();
virtual.label = roiLabels(keep);
virtual.fsample = data.fsample;
virtual.time = data.time;
virtual.trial = cell(1, nTrials);
for t = 1:nTrials
    V = zeros(numel(keep), nTime);
    sensor = data.trial{t};
    for rr = 1:numel(keep)
        r = keep(rr);
        idx = sourceIndices{r};
        signals = zeros(numel(idx), nTime);
        for s = 1:numel(idx)
            signals(s, :) = filters{idx(s)} * sensor;
        end
        V(rr, :) = weights{r} * signals;
    end
    virtual.trial{t} = V;
end

catSignals = zeros(numel(keep), nTime * nTrials);
for t = 1:nTrials
    catSignals(:, (t-1)*nTime + (1:nTime)) = virtual.trial{t};
end
C = corrcoef(catSignals');
off = C(triu(true(size(C)), 1));
off = off(isfinite(off));
if isempty(off)
    meanCorr = NaN;
    maxCorr = NaN;
else
    meanCorr = mean(abs(off));
    maxCorr = max(abs(off));
end

diagnostics.roiLabels = roiLabels(:);
diagnostics.validROI = validRoi;
diagnostics.nSources = cellfun(@numel, sourceIndices);
diagnostics.pcVarianceExplained = pcVar;
diagnostics.crossROICorrMean = meanCorr;
diagnostics.crossROICorrMax = maxCorr;
diagnostics.method = 'first_pc_fixed_across_trials';

end
