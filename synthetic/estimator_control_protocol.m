function p = estimator_control_protocol(mode)
%ESTIMATOR_CONTROL_PROTOCOL Scenarios, parameters and seeds for the estimator controls.
% Preflight uses the same model with 3 replications and its own seeds.

if nargin < 1, mode = 'preflight'; end
mode = validatestring(mode, {'preflight', 'evaluation'});
p.id = 'estimator-controls-v1';
p.mode = mode;
p.nReplications = 200;
p.baseSeed = 20261006;
if strcmp(mode, 'preflight')
    p.nReplications = 3;
    p.baseSeed = 90261006;
end
p.seedStride = 10000; % seed = baseSeed + scenarioIndex * stride + replication
p.scenarios = {'no_change', 'phase_consistency', 'snr_only', ...
               'instantaneous_shared', 'unequal_trials'};
p.scenarioTitles = {'No change', 'Phase consistency', 'SNR only', ...
                    'Instantaneous shared signal', 'Unequal trials (20 vs 80)'};
p.srate = 250;
p.epochWindowSec = [-0.5 1.5]; % half-open: 500 samples, exactly two seconds
p.frequenciesHz = [9 10 11 12];
p.signalVariance = 1; % sum of orthogonal sinusoids over the full epoch
p.nTrials = 80;
p.trialCounts = [20 40 80];
p.lagRadians = pi / 3;
p.phaseSD = 1.2;
p.phaseSDConsistent = 0.25;
p.phaseSDSnr = 0.5;
p.noiseSD = 2;
p.noiseSDSnr = [6 1]; % A low SNR, B high SNR; broadband, not spectral SNR
p.sharedVarianceFraction = 0.7;
p.connectivity.windowSec = [0 1];
p.connectivity.bands = struct('name', 'alpha', 'range', [8 13]);
p.connectivity.measures = {'dwpli', 'plv', 'coh'};
p.connectivity.minTrials = 12;
end
