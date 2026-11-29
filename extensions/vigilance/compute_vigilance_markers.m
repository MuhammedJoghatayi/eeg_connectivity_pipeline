function out = compute_vigilance_markers(EEG, labels, vcfg)
%COMPUTE_VIGILANCE_MARKERS Spectral vigilance/state-shift proxies per epoch.
%
%   out = compute_vigilance_markers(EEG, labels, vcfg)
%
% EEG must be an epoched EEGLAB-like struct with:
%   EEG.data      channels x samples x epochs
%   EEG.srate     sampling rate in Hz
%   EEG.times     sample times in milliseconds
%   EEG.chanlocs  struct array with .labels
%
% LABELS has fields:
%   labels.condition   one label per epoch
%   labels.transition  optional second label per epoch
%
% Markers use relative power and log power ratios, not absolute microvolt
% power, so a global amplitude scale doesn't change them. That suits
% within-recording state comparisons.
%
% Returned epochTable markers:
%   global_delta_relative
%   global_theta_relative
%   global_alpha_relative
%   global_beta_relative
%   global_slow_fast_logratio   log10((delta+theta)/(alpha+beta))
%   engagement_logratio        log10(beta/(theta+alpha))
%   frontal_theta_relative
%   frontal_theta_alpha_logratio
%   posterior_alpha_relative
%
% These are vigilance proxies, not a drowsiness score. Alpha can go either
% way depending on eyes open or closed and how sleepy someone is, so
% posterior alpha is reported without an assumed direction.

validate_eeg(EEG);
labels = normalize_labels(labels, size(EEG.data, 3));
validate_config(vcfg);

nTrials = size(EEG.data, 3);
chanLabels = {EEG.chanlocs.labels};
[frontIdx, frontMatched] = match_channels(vcfg.frontalChannels, chanLabels);
[postIdx, postMatched]   = match_channels(vcfg.posteriorChannels, chanLabels);

useFront = numel(frontIdx) >= vcfg.minRegionalChannels;
usePost  = numel(postIdx)  >= vcfg.minRegionalChannels;

[timeIdx, usedWindow] = select_window(EEG.times, vcfg.windowSec);
data = double(EEG.data(:, timeIdx, :));

% One-sided power spectral density for every channel and epoch.
[P, freqs] = one_sided_psd(data, EEG.srate);

bandPower.delta = integrate_band(P, freqs, vcfg.bands.delta, false);
bandPower.theta = integrate_band(P, freqs, vcfg.bands.theta, false);
bandPower.alpha = integrate_band(P, freqs, vcfg.bands.alpha, false);
bandPower.beta  = integrate_band(P, freqs, vcfg.bands.beta, true);

% Each band field is channels x trials. The four bands partition 1-30 Hz.
totalPower = bandPower.delta + bandPower.theta + bandPower.alpha + bandPower.beta;

epsPower = realmin('double');

gDelta = mean(bandPower.delta, 1)';
gTheta = mean(bandPower.theta, 1)';
gAlpha = mean(bandPower.alpha, 1)';
gBeta  = mean(bandPower.beta,  1)';
gTotal = mean(totalPower, 1)';

global_delta_relative = safe_ratio(gDelta, gTotal, epsPower);
global_theta_relative = safe_ratio(gTheta, gTotal, epsPower);
global_alpha_relative = safe_ratio(gAlpha, gTotal, epsPower);
global_beta_relative  = safe_ratio(gBeta,  gTotal, epsPower);
global_slow_fast_logratio = log10(max(gDelta + gTheta, epsPower) ./ ...
                                   max(gAlpha + gBeta, epsPower));
engagement_logratio = log10(max(gBeta, epsPower) ./ ...
                            max(gTheta + gAlpha, epsPower));

frontal_theta_relative = nan(nTrials, 1);
frontal_theta_alpha_logratio = nan(nTrials, 1);
if useFront
    fTheta = mean(bandPower.theta(frontIdx, :), 1)';
    fAlpha = mean(bandPower.alpha(frontIdx, :), 1)';
    fTotal = mean(totalPower(frontIdx, :), 1)';
    frontal_theta_relative = safe_ratio(fTheta, fTotal, epsPower);
    frontal_theta_alpha_logratio = log10(max(fTheta, epsPower) ./ max(fAlpha, epsPower));
end

posterior_alpha_relative = nan(nTrials, 1);
if usePost
    pAlpha = mean(bandPower.alpha(postIdx, :), 1)';
    pTotal = mean(totalPower(postIdx, :), 1)';
    posterior_alpha_relative = safe_ratio(pAlpha, pTotal, epsPower);
end

trialIndex = (1:nTrials)';
condition  = labels.condition(:);
transition = labels.transition(:);

out.epochTable = table(trialIndex, condition, transition, ...
    global_delta_relative, global_theta_relative, global_alpha_relative, ...
    global_beta_relative, global_slow_fast_logratio, engagement_logratio, ...
    frontal_theta_relative, frontal_theta_alpha_logratio, posterior_alpha_relative);

out.markerNames = { ...
    'global_delta_relative', ...
    'global_theta_relative', ...
    'global_alpha_relative', ...
    'global_beta_relative', ...
    'global_slow_fast_logratio', ...
    'engagement_logratio', ...
    'frontal_theta_relative', ...
    'frontal_theta_alpha_logratio', ...
    'posterior_alpha_relative'};

% Expected direction under lower vigilance is metadata only; nothing turns
% the panel into a drowsy/not-drowsy call.
out.expectedDirection = struct( ...
    'global_delta_relative', 0, ...        % context dependent
    'global_theta_relative', 1, ...
    'global_alpha_relative', 0, ...        % eyes-open/closed dependent
    'global_beta_relative', -1, ...
    'global_slow_fast_logratio', 1, ...
    'engagement_logratio', -1, ...
    'frontal_theta_relative', 1, ...
    'frontal_theta_alpha_logratio', 0, ...
    'posterior_alpha_relative', 0);

out.channelLabels = chanLabels(:);
out.regions.frontal.requested  = vcfg.frontalChannels;
out.regions.frontal.matched    = frontMatched;
out.regions.frontal.usable     = useFront;
out.regions.posterior.requested = vcfg.posteriorChannels;
out.regions.posterior.matched   = postMatched;
out.regions.posterior.usable    = usePost;
out.windowSec = usedWindow;
out.frequencyResolutionHz = freqs(2) - freqs(1);
out.frequenciesHz = freqs;
out.bandDefinitions = vcfg.bands;
out.notes = {};
if ~useFront
    out.notes{end+1} = sprintf('Frontal regional markers unavailable: %d matched channel(s), minimum %d.', ...
        numel(frontIdx), vcfg.minRegionalChannels);
end
if ~usePost
    out.notes{end+1} = sprintf('Posterior regional markers unavailable: %d matched channel(s), minimum %d.', ...
        numel(postIdx), vcfg.minRegionalChannels);
end

end

% =========================================================================

function validate_eeg(EEG)
if ~isstruct(EEG) || ~isfield(EEG, 'data') || ndims(EEG.data) ~= 3
    error('compute_vigilance_markers:notEpoched', ...
          'EEG.data must be channels x samples x epochs.');
end
if ~isfield(EEG, 'srate') || ~isscalar(EEG.srate) || EEG.srate <= 0
    error('compute_vigilance_markers:badSrate', 'EEG.srate must be a positive scalar.');
end
if ~isfield(EEG, 'times') || numel(EEG.times) ~= size(EEG.data, 2)
    error('compute_vigilance_markers:badTimes', ...
          'EEG.times must contain one time value per sample.');
end
if ~isfield(EEG, 'chanlocs') || numel(EEG.chanlocs) ~= size(EEG.data, 1) || ...
        ~isfield(EEG.chanlocs, 'labels')
    error('compute_vigilance_markers:badChannels', ...
          'EEG.chanlocs must contain one .labels entry per channel.');
end
end

function labels = normalize_labels(labels, nTrials)
if ~isstruct(labels) || ~isfield(labels, 'condition')
    error('compute_vigilance_markers:noLabels', ...
          'labels.condition is required.');
end
labels.condition = cellstr_column(labels.condition);
if numel(labels.condition) ~= nTrials
    error('compute_vigilance_markers:labelCount', ...
          'labels.condition must contain one label per epoch.');
end
if ~isfield(labels, 'transition') || isempty(labels.transition)
    labels.transition = repmat({''}, nTrials, 1);
else
    labels.transition = cellstr_column(labels.transition);
    if numel(labels.transition) ~= nTrials
        error('compute_vigilance_markers:labelCount', ...
              'labels.transition must contain one label per epoch.');
    end
end
end

function c = cellstr_column(x)
if isstring(x)
    c = cellstr(x(:));
elseif iscell(x)
    c = x(:);
elseif ischar(x)
    c = cellstr(x);
    c = c(:);
else
    error('compute_vigilance_markers:badLabels', ...
          'Epoch labels must be a cell array, string array or character array.');
end
for k = 1:numel(c)
    if isstring(c{k}), c{k} = char(c{k}); end
    if isempty(c{k}), c{k} = ''; end
    if ~ischar(c{k})
        error('compute_vigilance_markers:badLabels', 'Every epoch label must be text.');
    end
end
end

function validate_config(vcfg)
required = {'bands','frontalChannels','posteriorChannels','minRegionalChannels'};
for k = 1:numel(required)
    if ~isfield(vcfg, required{k})
        error('compute_vigilance_markers:badConfig', 'Missing cfg.vigilance.%s.', required{k});
    end
end
names = {'delta','theta','alpha','beta'};
for k = 1:numel(names)
    if ~isfield(vcfg.bands, names{k}) || numel(vcfg.bands.(names{k})) ~= 2
        error('compute_vigilance_markers:badConfig', 'cfg.vigilance.bands.%s must be [low high].', names{k});
    end
end
if vcfg.minRegionalChannels < 1
    error('compute_vigilance_markers:badConfig', 'minRegionalChannels must be >= 1.');
end
end

function [idx, matched] = match_channels(requested, available)
idx = [];
matched = {};
for k = 1:numel(requested)
    hit = find(strcmpi(requested{k}, available), 1, 'first');
    if ~isempty(hit)
        idx(end+1) = hit; %#ok<AGROW>
        matched{end+1} = available{hit}; %#ok<AGROW>
    end
end
idx = unique(idx, 'stable');
matched = matched(:)';
end

function [idx, usedWindow] = select_window(timesMs, requested)
timesSec = double(timesMs(:)) / 1000;
if isempty(requested)
    idx = true(size(timesSec));
    usedWindow = [timesSec(1), timesSec(end)];
else
    if numel(requested) ~= 2 || requested(1) >= requested(2)
        error('compute_vigilance_markers:badWindow', 'cfg.vigilance.windowSec must be [] or [start end].');
    end
    idx = timesSec >= requested(1) & timesSec <= requested(2);
    if sum(idx) < 16
        error('compute_vigilance_markers:shortWindow', ...
              'The selected spectral window contains fewer than 16 samples.');
    end
    usedWindow = requested;
end
end

function [P, f] = one_sided_psd(data, fs)
% DATA: channels x samples x trials. P: channels x frequency x trials.
[nChan, nTime, nTrials] = size(data);
if nTime < 16
    error('compute_vigilance_markers:shortEpoch', ...
          'At least 16 samples are required for spectral estimation.');
end

n = (0:(nTime - 1))';
if nTime == 1
    w = 1;
else
    w = 0.5 - 0.5 * cos(2 * pi * n / (nTime - 1));
end
w = reshape(w, [1, nTime, 1]);

% Remove the epoch/channel mean before windowing.
data = data - mean(data, 2);
xw = data .* w;
nfft = 2^nextpow2(nTime);
X = fft(xw, nfft, 2);
nPos = floor(nfft / 2) + 1;
X = X(:, 1:nPos, :);
scale = fs * sum((squeeze(w(1, :, 1))).^2);
P = abs(X).^2 / scale;
if nfft > 2
    if rem(nfft, 2) == 0
        P(:, 2:(end - 1), :) = 2 * P(:, 2:(end - 1), :);
    else
        P(:, 2:end, :) = 2 * P(:, 2:end, :);
    end
end
f = (0:(nPos - 1)) * (fs / nfft);

% Preserve a predictable 3-D shape when nChan or nTrials is one.
P = reshape(P, [nChan, nPos, nTrials]);
end

function power = integrate_band(P, f, range, includeUpper)
if includeUpper
    mask = f >= range(1) & f <= range(2);
else
    mask = f >= range(1) & f < range(2);
end
if ~any(mask)
    error('compute_vigilance_markers:emptyBand', ...
          'No FFT bin falls inside the requested band [%g %g] Hz.', range(1), range(2));
end
df = f(2) - f(1);
power = squeeze(sum(P(:, mask, :), 2) * df);
if isvector(power)
    power = reshape(power, size(P, 1), size(P, 3));
end
end

function r = safe_ratio(num, den, floorValue)
r = max(num, 0) ./ max(den, floorValue);
end
