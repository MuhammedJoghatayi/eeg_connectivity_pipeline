function info = generate_synthetic_dataset(outputDir, options)
%GENERATE_SYNTHETIC_DATASET Write a small synthetic dataset for the demo.
%
%   info = generate_synthetic_dataset(outputDir)
%   info = generate_synthetic_dataset(outputDir, options)
%
% All values are synthetic. The generator is seeded, so two runs produce
% identical results.
%
% OPTIONS (all optional)
%   nSubjects       default 5 (one of them built deliberately to fail QC)
%   badSubject      index of the pseudo-subject that fails channel QC (4)
%   srate           default 500
%   seed            default 42
%   nSingleTrials   trials per single-task block, per phase (12)
%   nMixedTrials    trials in the mixed block, per phase (44)
%   interTrialSec   onset to onset (1.3)
%   exposureGapSec  pause between the two phases (45)
%   couplingPre     shared alpha amplitude multiplier before exposure (0.30)
%   couplingPost    shared alpha amplitude multiplier after exposure (0.75)
%   lagSec          lag between the coupled groups (0.020)
%
% What is planted
%   Left posterior channels (P3 P7 PO3 O1) and right posterior channels
%   (P4 P8 PO4 O2) share an alpha oscillation on every trial, with the right
%   group lagging the left by lagSec. The shared signal has greater amplitude
%   after the exposure. The relative phase is fixed in both phases; these
%   settings change amplitude, not phase consistency.
%
%   The demo checks that this stronger shared signal yields higher dWPLI
%   after preprocessing; it does not separate phase coupling from SNR.
%
% Also planted, to give the cleaning stages something to do
%   line noise, eye-blink-like frontal deflections, temporal muscle bursts,
%   occasional large-amplitude epochs, and one pseudo-subject with noisy
%   channels plus enough flat ones to exceed the default 15% channel-QC
%   limit on their own.

if nargin < 2
    options = struct();
end
options = fill_defaults(options);

rng(options.seed);

if ~isfolder(outputDir)
    mkdir(outputDir);
end

labels = channel_labels();
layout = channel_layout();
nChannels = numel(labels);

info.recordings     = cell(1, options.nSubjects);
info.labels         = labels;
info.nChannels      = nChannels;
info.triggerChannel = nChannels + 1;
info.srate          = options.srate;
info.options        = options;
info.coupledLeft    = find(ismember(labels, {'P3', 'P7', 'PO3', 'O1'}));
info.coupledRight   = find(ismember(labels, {'P4', 'P8', 'PO4', 'O2'}));
info.badSubject     = '';

for s = 1:options.nSubjects
    id = sprintf('rec%02d', s);
    folder = fullfile(outputDir, id);
    if ~isfolder(folder)
        mkdir(folder);
    end

    schedule = build_schedule(options);
    data = background_activity(nChannels, schedule.nSamples, options, layout);
    data = inject_coupling(data, schedule, options, info.coupledLeft, info.coupledRight);
    data = add_artifacts(data, labels, options);

    if s == options.badSubject
        data = spoil_channels(data, options);
        info.badSubject = id;
    end

    trigger = build_trigger(schedule, options);

    % Two part files, split where the exposure pause sits: a real session
    % interrupted halfway would be recorded the same way.
    splitSample = schedule.phaseSplitSample;
    segments = {1:(splitSample - 1), splitSample:schedule.nSamples};
    for p = 1:numel(segments)
        payload.data  = [data(:, segments{p}); trigger(segments{p})];
        payload.srate = options.srate;
        payload.labels = [labels, {'STATUS'}];
        save(fullfile(folder, sprintf('%s_part%d.mat', id, p)), '-struct', 'payload');
    end

    info.recordings{s} = id;
end

end

% =========================================================================

function options = fill_defaults(options)

defaults = struct( ...
    'nSubjects', 5, ...
    'badSubject', 4, ...
    'srate', 500, ...
    'seed', 42, ...
    'nSingleTrials', 12, ...
    'nMixedTrials', 44, ...
    'interTrialSec', 1.3, ...
    'exposureGapSec', 45, ...
    'blockGapSec', 8, ...
    'subBlockPauseSec', 9, ...
    'couplingPre', 0.30, ...
    'couplingPost', 0.75, ...
    'alphaHz', 10, ...
    'lagSec', 0.020, ...
    'amplitudeUv', 25);

names = fieldnames(defaults);
for k = 1:numel(names)
    if ~isfield(options, names{k}) || isempty(options.(names{k}))
        options.(names{k}) = defaults.(names{k});
    end
end

end

% -------------------------------------------------------------------------

function labels = channel_labels()
% A standard 32-channel 10-20 set, so EEGLAB can find the coordinates in
% its standard template.

labels = {'Fp1', 'AF3', 'F7', 'F3', 'FC1', 'FC5', 'T7', 'C3', ...
          'CP1', 'CP5', 'P7', 'P3', 'Pz', 'PO3', 'O1', 'Oz', ...
          'O2', 'PO4', 'P4', 'P8', 'CP6', 'CP2', 'C4', 'T8', ...
          'FC6', 'FC2', 'F4', 'F8', 'AF4', 'Fp2', 'Fz', 'Cz'};

end

% -------------------------------------------------------------------------

function layout = channel_layout()
% Coarse 2-D positions for those labels, left-right by x and front-back by y.
%
% Used only to give the synthetic data plausible spatial correlation: nearby
% channels share more of each latent source. Without that, every channel
% would look uncorrelated with its neighbors and clean_rawdata would flag the
% whole montage as bad.

layout = [ ...
   -0.3  0.9;  -0.2  0.7;  -0.7  0.5;  -0.4  0.5;  -0.2  0.3;  -0.6  0.3; ...
   -0.9  0.0;  -0.5  0.0;  -0.2 -0.3;  -0.6 -0.3;  -0.8 -0.6;  -0.4 -0.6; ...
    0.0 -0.6;  -0.2 -0.8;  -0.3 -1.0;   0.0 -1.0;   0.3 -1.0;   0.2 -0.8; ...
    0.4 -0.6;   0.8 -0.6;   0.6 -0.3;   0.2 -0.3;   0.5  0.0;   0.9  0.0; ...
    0.6  0.3;   0.2  0.3;   0.4  0.5;   0.7  0.5;   0.2  0.7;   0.3  0.9; ...
    0.0  0.5;   0.0  0.0];

end

% -------------------------------------------------------------------------

function schedule = build_schedule(options)
% Place every marker and trial on the time axis.
%
% Pauses between blocks are short and the pause between phases is long, so
% the gap rule finds the exposure boundary and ignores ordinary block
% changes.

srate = options.srate;
interTrial = round(options.interTrialSec * srate);

schedule.markers = zeros(0, 2);   % [sample code]
schedule.trials  = zeros(0, 3);   % [sample phaseIndex taskIndex]

cursor = round(2 * srate);
schedule.phaseSplitSample = [];

for phase = 1:2
    if phase == 2
        schedule.phaseSplitSample = cursor;
    end

    for blockType = 1:3
        switch blockType
            case 1
                schedule.markers(end+1, :) = [cursor, 31];
                tasks = ones(1, options.nSingleTrials);
            case 2
                schedule.markers(end+1, :) = [cursor, 32];
                tasks = 2 * ones(1, options.nSingleTrials);
            case 3
                schedule.markers(end+1, :) = [cursor, 33];
                tasks = randi(2, 1, options.nMixedTrials);
        end
        cursor = cursor + round(0.8 * srate);

        for t = 1:numel(tasks)
            if blockType == 3 && t == round(numel(tasks) / 2) + 1
                % A pause inside the mixed block, so the predecessor rule has a real
                % break to work with.
                schedule.markers(end+1, :) = [cursor, 41];
                cursor = cursor + round(options.subBlockPauseSec * srate);
            end

            schedule.markers(end+1, :) = [cursor, 10 + tasks(t)];
            schedule.trials(end+1, :)  = [cursor, phase, tasks(t)];
            schedule.markers(end+1, :) = [cursor + round(0.6 * srate), 20 + tasks(t)];

            cursor = cursor + interTrial;
        end

        if blockType < 3
            schedule.markers(end+1, :) = [cursor, 41];
            cursor = cursor + round(options.blockGapSec * srate);
        end
    end

    if phase == 1
        schedule.markers(end+1, :) = [cursor, 41];
        cursor = cursor + round(options.exposureGapSec * srate);
    end
end

schedule.nSamples = cursor + round(3 * srate);

end

% -------------------------------------------------------------------------

function data = background_activity(nChannels, nSamples, options, layout)
% Band-limited latent sources mixed onto the channels by spatial proximity,
% plus a little independent sensor noise.

srate = options.srate;

bands   = [1 4; 4 8; 8 13; 13 30; 30 45];
weights = [1.0 0.8 0.9 0.4 0.2];         % roughly 1/f, with an alpha bump
sourcePositions = [-0.5 -0.7; 0.5 -0.7; -0.5 0.4; 0.5 0.4; 0 0; 0 -0.2];
sigma = 0.55;

data = zeros(nChannels, nSamples);

for s = 1:size(sourcePositions, 1)
    source = zeros(1, nSamples);
    for b = 1:size(bands, 1)
        % bandpass treats columns as signals, so filter a column and
        % transpose back to the channels-by-samples convention used here.
        source = source + weights(b) * bandpass(randn(nSamples, 1), bands(b, :), srate)';
    end

    distance = sqrt(sum((layout - repmat(sourcePositions(s, :), nChannels, 1)) .^ 2, 2));
    mixing = exp(-(distance .^ 2) / (2 * sigma ^ 2));

    data = data + mixing * source;
end

data = data + 0.25 * randn(nChannels, nSamples);

% scale to microvolt-like amplitudes
data = options.amplitudeUv * data / mean(std(data, 0, 2));

end

% -------------------------------------------------------------------------

function data = inject_coupling(data, schedule, options, leftIdx, rightIdx)
% Add a lagged alpha oscillation to two posterior groups on every trial.

srate = options.srate;
burst = round(1.0 * srate);
t = (0:(burst - 1)) / srate;
taper = sin(pi * (0:(burst - 1)) / (burst - 1)) .^ 2;
lagRadians = 2 * pi * options.alphaHz * options.lagSec;

for k = 1:size(schedule.trials, 1)
    onset = schedule.trials(k, 1);
    if schedule.trials(k, 2) == 2
        amplitude = options.couplingPost;
    else
        amplitude = options.couplingPre;
    end

    idx = onset:(onset + burst - 1);
    if idx(end) > size(data, 2)
        continue;
    end

    phase = 2 * pi * rand;
    left  = amplitude * options.amplitudeUv * taper .* ...
            sin(2 * pi * options.alphaHz * t + phase);
    right = amplitude * options.amplitudeUv * taper .* ...
            sin(2 * pi * options.alphaHz * t + phase - lagRadians);

    data(leftIdx, idx)  = data(leftIdx, idx)  + repmat(left, numel(leftIdx), 1);
    data(rightIdx, idx) = data(rightIdx, idx) + repmat(right, numel(rightIdx), 1);
end

end

% -------------------------------------------------------------------------

function data = add_artifacts(data, labels, options)
% Line noise, blinks, muscle bursts and a few large-amplitude stretches.

srate = options.srate;
[nChannels, nSamples] = size(data);
t = (0:(nSamples - 1)) / srate;

% line noise, slightly stronger on a few channels
lineAmplitude = 1 + 2 * rand(nChannels, 1);
data = data + (lineAmplitude * sin(2 * pi * 50 * t));

% eye blinks: slow, large, frontal
frontal = find(ismember(labels, {'Fp1', 'Fp2', 'AF3', 'AF4', 'F7', 'F8'}));
blinkWidth = round(0.3 * srate);
blinkShape = hann_window(blinkWidth)';
nBlinks = round(nSamples / srate / 8);
frontalWeight = linspace(1, 0.5, numel(frontal))';
for k = 1:nBlinks
    onset = randi(nSamples - blinkWidth);
    idx = onset:(onset + blinkWidth - 1);
    amplitude = 120 + 60 * rand;
    data(frontal, idx) = data(frontal, idx) + ...
        (amplitude * frontalWeight) * blinkShape;
end

% muscle bursts: high frequency, temporal
temporal = find(ismember(labels, {'T7', 'T8', 'FC5', 'FC6'}));
burstWidth = round(0.4 * srate);
nBursts = round(nSamples / srate / 20);
for k = 1:nBursts
    onset = randi(nSamples - burstWidth);
    idx = onset:(onset + burstWidth - 1);
    noise = bandpass(randn(burstWidth, numel(temporal)), ...
                     [25, min(100, srate / 2 - 5)], srate)';
    data(temporal, idx) = data(temporal, idx) + 25 * noise;
end

% a few very large stretches, to give epoch rejection something to remove
nHits = 6;
hitWidth = round(0.8 * srate);
for k = 1:nHits
    onset = randi(nSamples - hitWidth);
    idx = onset:(onset + hitWidth - 1);
    channel = randi(nChannels);
    data(channel, idx) = data(channel, idx) + 600 * hann_window(hitWidth)';
end

end

% -------------------------------------------------------------------------

function data = spoil_channels(data, options)
% Six flat channels alone are 18.75% of the 32-channel montage, above the
% default 15% QC limit. Exclusion does not depend on detecting the noise.

nChannels = size(data, 1);
flatIdx  = [3 8 10 21 27 28];
noisyIdx = [6 14 19 24];

if max([flatIdx noisyIdx]) > nChannels
    error('generate_synthetic_dataset:tooFewChannels', ...
          'The spoiled-channel indices do not fit a %d-channel montage.', nChannels);
end

data(flatIdx, :)  = 0;
data(noisyIdx, :) = 150 * randn(numel(noisyIdx), size(data, 2));

end

% -------------------------------------------------------------------------

function trigger = build_trigger(schedule, options)
% Write the codes onto a trigger channel as short pulses.

trigger = zeros(1, schedule.nSamples);
pulseWidth = max(2, round(0.004 * options.srate));

for k = 1:size(schedule.markers, 1)
    onset = schedule.markers(k, 1);
    idx = onset:min(onset + pulseWidth - 1, schedule.nSamples);
    trigger(idx) = schedule.markers(k, 2);
end

end

% -------------------------------------------------------------------------

function w = hann_window(n)
% Local Hann window, so the generator does not depend on which toolbox
% provides hann/hanning in a given installation.

w = 0.5 * (1 - cos(2 * pi * (0:(n - 1))' / (n - 1)));

end
