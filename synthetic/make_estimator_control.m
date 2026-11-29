function sample = make_estimator_control(p, scenario, seed)
%MAKE_ESTIMATOR_CONTROL One seeded realization, latent parts included.
% Returns epoched input for compute_connectivity, the ground truth per
% condition and the named paired comparisons. No filtering, re-referencing,
% ICA or QC. Manipulated A/B pairs reuse latent draws, which cuts Monte
% Carlo noise; different seeds give independent realizations.

scenario = validatestring(scenario, p.scenarios);
previousRng = rng;
restoreRng = onCleanup(@() rng(previousRng)); %#ok<NASGU>
rng(seed, 'twister');
n = p.nTrials;
t = (round(p.epochWindowSec(1) * p.srate): ...
     round(p.epochWindowSec(2) * p.srate)-1) / p.srate;
k = numel(p.frequenciesHz);
phase = 2*pi*rand(k, n);
z = randn(k, n);
noiseA = randn(2, numel(t), n);
deltaA = p.lagRadians + p.phaseSD*z;
signalA = lagged_pair(p, t, phase, deltaA);
noiseB = noiseA;
signalB = signalA;
deltaB = deltaA;
noiseScales = [p.noiseSD p.noiseSD];

switch scenario
    case 'no_change'
        % Independent samples from the same nonzero-dependence model; an
        % identical A/B copy would make the null difference trivially zero.
        phaseB = 2*pi*rand(k, n);
        deltaB = p.lagRadians + p.phaseSD*randn(k, n);
        signalB = lagged_pair(p, t, phaseB, deltaB);
        noiseB = randn(size(noiseA));
    case 'phase_consistency'
        deltaB = p.lagRadians + p.phaseSDConsistent*z;
        signalB = lagged_pair(p, t, phase, deltaB);
    case 'snr_only'
        deltaA = p.lagRadians + p.phaseSDSnr*z;
        deltaB = deltaA;
        signalA = lagged_pair(p, t, phase, deltaA);
        signalB = signalA;
        noiseScales = p.noiseSDSnr;
    case 'instantaneous_shared'
        % Intrinsic X, Y and common input are independent phase ensembles.
        independentY = 2*pi*rand(k, n);
        commonPhase = 2*pi*rand(k, n);
        signalA = cat(1, oscillation(p, t, phase), ...
                         oscillation(p, t, independentY));
        common = oscillation(p, t, commonPhase);
        rho = p.sharedVarianceFraction;
        signalB = sqrt(1-rho)*signalA + sqrt(rho)*repmat(common, [2 1 1]);
        % No single prescribed inter-channel phase offset describes mixing.
        deltaA = []; deltaB = [];
    case 'unequal_trials'
        % Independent channels and independent A/B pools: zero population
        % dependence, same powers/noise, differing only in sample counts.
        deltaA = 2*pi*rand(k, n);
        signalA = lagged_pair(p, t, phase, deltaA);
        deltaB = 2*pi*rand(k, n);
        signalB = lagged_pair(p, t, 2*pi*rand(k, n), deltaB);
        noiseB = randn(size(noiseA));
end

A = condition('A', signalA, noiseScales(1)*noiseA, deltaA);
B = condition('B', signalB, noiseScales(2)*noiseB, deltaB);
sample.comparisons = struct('name', 'main', 'conditionA', 'A', 'conditionB', 'B');
if strcmp(scenario, 'unequal_trials')
    A = subset_condition(A, p.trialCounts(1), 'A20');
    B.label = 'B80';
    B20 = subset_condition(B, p.trialCounts(1), 'B20');
    B40 = subset_condition(B, p.trialCounts(2), 'B40');
    sample.truth = [A B B20 B40];
    sample.comparisons = struct('name', {'main','matched20','intermediate40'}, ...
        'conditionA', {'A20','A20','A20'}, 'conditionB', {'B80','B20','B40'});
else
    sample.truth = [A B];
end

sample.scenario = scenario;
sample.seed = seed;
sample.EEG.data = cat(3, sample.truth.data);
sample.EEG.srate = p.srate;
sample.EEG.times = 1000*t;
sample.EEG.trials = size(sample.EEG.data, 3);
sample.EEG.nbchan = 2;
sample.EEG.chanlocs = struct('labels', {'X', 'Y'});
labels = cell(1, numel(sample.truth));
for c = 1:numel(sample.truth)
    labels{c} = repmat({sample.truth(c).label}, size(sample.truth(c).data, 3), 1);
end
sample.labels.condition = vertcat(labels{:});
sample.labels.transition = repmat({''}, sample.EEG.trials, 1);
end

function signal = lagged_pair(p, t, phase, delta)
signal = cat(1, oscillation(p, t, phase), oscillation(p, t, phase-delta));
end

function signal = oscillation(p, t, phase)
% sqrt(2/K) gives unit mean-square power over the two-second epoch.
n = size(phase, 2);
signal = zeros(1, numel(t), n);
amplitude = sqrt(2*p.signalVariance/numel(p.frequenciesHz));
for f = 1:numel(p.frequenciesHz)
    angle = 2*pi*p.frequenciesHz(f)*t + reshape(phase(f, :), [1 1 n]);
    signal = signal + amplitude*sin(angle);
end
end

function c = condition(label, signal, noise, delta)
c.label = label;
c.data = signal + noise;
c.signal = signal;
c.noise = noise;
c.phaseDifference = delta;
end

function c = subset_condition(c, n, label)
% Nested prefixes are fixed before estimation. Trials are iid, so taking
% the first n is random subsampling, not selection by an estimate.
c.label = label;
c.data = c.data(:, :, 1:n);
c.signal = c.signal(:, :, 1:n);
c.noise = c.noise(:, :, 1:n);
c.phaseDifference = c.phaseDifference(:, 1:n);
end
