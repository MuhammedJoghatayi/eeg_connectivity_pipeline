function out = run_eegmmidb_study(dataDir, workDir)
%RUN_EEGMMIDB_STUDY Eyes-closed vs eyes-open rest on EEGMMIDB, per PLAN.md.
%
%   out = run_eegmmidb_study(dataDir)
%   out = run_eegmmidb_study(dataDir, workDir)
%
% dataDir is your local copy of the dataset (<dataDir>/S001/S001R01.edf ...).
% Nothing from it goes into the repository: converted recordings and all
% results are written to workDir, by default <repo>/derivatives/eegmmidb.
%
% Runs the core pipeline, then graph, group inference and vigilance, then
% the primary endpoint from PLAN.md. Subjects and settings are fixed there;
% change the plan first, not this file.
%
% Needs the full stack, BCT and EEGLAB's Biosig plugin.

here = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(here));
if nargin < 2 || isempty(workDir)
    workDir = fullfile(repoRoot, 'derivatives', 'eegmmidb');
end
addpath(repoRoot, here);

subjects = 1:20;                       % S001 to S020

cfg = config_eegmmidb(workDir);

% pop_biosig ships with EEGLAB; the EDF reader it calls (sopen) is the Biosig plugin
if exist('sopen', 'file') ~= 2
    error('run_eegmmidb_study:noBiosig', ...
          'Install the Biosig extension (File > Manage EEGLAB extensions) to read EDF+.');
end

% ---- convert ------------------------------------------------------------
notConverted = cell(0, 2);
for s = subjects
    id = sprintf('S%03d', s);
    EEG = eegmmidb_to_eeglab(dataDir, id);
    if EEG.srate ~= cfg.recording.expectedSrate
        % PLAN.md: the one exclusion allowed before the pipeline's own QC
        notConverted(end + 1, :) = {id, sprintf('sampled at %g Hz', EEG.srate)}; %#ok<AGROW>
        fprintf('%s not converted: %s\n', id, notConverted{end, 2});
        continue;
    end
    eeglab_to_parts(cfg, EEG, id);
end

% ---- pipeline and extensions --------------------------------------------
out.core      = run_pipeline(cfg);
out.graph     = run_graph_analysis(cfg);
out.stats     = run_group_inference(cfg);
out.vigilance = run_vigilance_analysis(cfg);
out.notConverted = notConverted;

% ---- primary endpoint ---------------------------------------------------
[out.endpoint, out.endpointTest] = primary_endpoint(cfg, out.core.group);
endpointFile = fullfile(cfg.paths.derivatives, 'group', 'eegmmidb_primary_endpoint.csv');
writetable(out.endpoint, endpointFile);

control = out.vigilance.groupTests( ...
    strcmp(out.vigilance.groupTests.marker, 'posterior_alpha_relative'), :);

fprintf('\n== EEGMMIDB study ==\n');
fprintf('Converted %d of %d; in the contrast: %d\n', ...
        numel(subjects) - size(notConverted, 1), numel(subjects), height(out.endpoint));
fprintf('Primary endpoint, mean alpha dWPLI, eyes closed minus eyes open:\n');
fprintf('  mean %+.3f, range %+.3f to %+.3f, positive in %d of %d, sign-flip p = %.4f\n', ...
        out.endpointTest.mean, min(out.endpoint.dwpli_diff), max(out.endpoint.dwpli_diff), ...
        sum(out.endpoint.dwpli_diff > 0), height(out.endpoint), out.endpointTest.pPermutation);
fprintf('Positive control, posterior relative alpha (open -> closed):\n');
if isempty(control)
    fprintf('  no row for posterior_alpha_relative; see the vigilance outputs\n');
else
    fprintf('  %.3f -> %.3f, n = %d, sign-flip p = %.4f\n', ...
            control.preMean(1), control.postMean(1), control.n(1), control.pPermutation(1));
end
fprintf('Per-recording values: %s\n', endpointFile);

end

% -------------------------------------------------------------------------

function [T, test] = primary_endpoint(cfg, group)
% Per recording: mean over all channel pairs of the alpha-band estimate, in
% each condition, and the difference (condB - condA = closed - open). PLV
% and coherence are listed next to dWPLI; only dWPLI is tested.

alpha = strcmp(group.bandNames, 'alpha');
if nnz(alpha) ~= 1
    error('run_eegmmidb_study:noAlphaBand', 'Expected exactly one band named alpha.');
end
nChannels = numel(group.channelLabels);
pairs = triu(true(nChannels), 1);

T = group.trialCounts;
T.Properties.VariableNames = {'recording', 'nEpochsOpen', 'nEpochsClosed'};
measures = {'dwpli', 'plv', 'coh'};
for m = 1:numel(measures)
    name = measures{m};
    eyesOpen = nan(height(T), 1);
    eyesClosed = nan(height(T), 1);
    for r = 1:height(T)
        a = squeeze(group.A.(name)(r, :, :, alpha));
        b = squeeze(group.B.(name)(r, :, :, alpha));
        eyesOpen(r) = mean(a(pairs));
        eyesClosed(r) = mean(b(pairs));
    end
    T.([name '_open']) = eyesOpen;
    T.([name '_closed']) = eyesClosed;
    T.([name '_diff']) = eyesClosed - eyesOpen;
end

rng(cfg.rngSeed);
test = paired_signflip_test(T.dwpli_diff, cfg.stats.graph.nPermutations);

end
