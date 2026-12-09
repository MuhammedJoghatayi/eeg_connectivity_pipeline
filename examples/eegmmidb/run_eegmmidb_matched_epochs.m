
function out = run_eegmmidb_matched_epochs(workDir)
%% Matched-epoch sensitivity analysis of the EEGMMIDB primary endpoint.
%% Reuses cleaned epochs without repeating preprocessing or QC.

here = fileparts(mfilename('fullpath'));
repoRoot = fileparts(fileparts(here));

if nargin < 1 || isempty(workDir)
    workDir = fullfile(repoRoot, 'derivatives', 'eegmmidb');
end

deriv = fullfile(workDir, 'derivatives');
groupDir = fullfile(deriv, 'group');
epochDir = fullfile(deriv, 'epochs');

%% Load original results and configuration

G = load(fullfile(groupDir, 'EyesClosedVsOpen.mat'), 'group');
cfg = G.group.config;

T = readtable( ...
    fullfile(groupDir, 'eegmmidb_primary_endpoint.csv'), ...
    'TextType', 'string');

% Preserve all original frequency bands and spectral settings.
% Only dWPLI is required for this analysis.
cfg.connectivity.measures = {'dwpli'};
cfg.verbose = false;

condA = cfg.contrast.condA;   % Eyes open
condB = cfg.contrast.condB;   % Eyes closed

nDraws = 100;
seed = 42;
stream = RandStream('mt19937ar', 'Seed', seed);

nSubjects = height(T);

matchedA = nan(nSubjects, nDraws);
matchedB = nan(nSubjects, nDraws);
nMatched = nan(nSubjects, 1);

%% Participant-level resampling

for s = 1:nSubjects

    id = char(T.recording(s));

    fprintf('\n%s (%d/%d)\n', id, s, nSubjects);

    S = load(fullfile(epochDir, [id '.mat']), 'record');
    rec = S.record;

    assert(rec.include, 'Unexpected excluded participant: %s', id);

    idxA = find(strcmp(rec.labels.condition, condA));
    idxB = find(strcmp(rec.labels.condition, condB));

    nA = numel(idxA);
    nB = numel(idxB);
    k = min(nA, nB);

    assert(nA == T.nEpochsOpen(s));
    assert(nB == T.nEpochsClosed(s));
    assert(k >= cfg.connectivity.minTrials);

    nMatched(s) = k;

    %% Reproduce original unmatched estimates

    original = compute_connectivity(cfg, rec.EEG, rec.labels);

    a0 = mean_alpha_dwpli(original, condA);
    b0 = mean_alpha_dwpli(original, condB);

    assert(abs(a0 - T.dwpli_open(s)) < 1e-8, ...
        'Original eyes-open estimate mismatch: %s', id);

    assert(abs(b0 - T.dwpli_closed(s)) < 1e-8, ...
        'Original eyes-closed estimate mismatch: %s', id);

    fprintf('  Open: %d | Closed: %d | Matched: %d\n', ...
        nA, nB, k);

    %% Resample only the condition with more epochs

    for b = 1:nDraws

        if nA > nB

            selected = sort(idxA(randperm(stream, nA, k)));

            matchedA(s,b) = subset_estimate( ...
                cfg, rec, selected, condA);

            matchedB(s,b) = b0;

        elseif nB > nA

            selected = sort(idxB(randperm(stream, nB, k)));

            matchedA(s,b) = a0;

            matchedB(s,b) = subset_estimate( ...
                cfg, rec, selected, condB);

        else

            % Already matched: no resampling is necessary.
            matchedA(s,b) = a0;
            matchedB(s,b) = b0;

        end
    end

    fprintf('  Original difference: %+.5f\n', b0 - a0);
    fprintf('  Matched difference:  %+.5f\n', ...
        mean(matchedB(s,:) - matchedA(s,:)));

end

%% Participant-level summary

delta = matchedB - matchedA;

assert(all(isfinite(delta(:))), ...
    'Nonfinite matched-epoch estimate encountered.');

R = table( ...
    T.recording, ...
    T.nEpochsOpen, ...
    T.nEpochsClosed, ...
    nMatched, ...
    T.dwpli_diff, ...
    mean(matchedA, 2), ...
    mean(matchedB, 2), ...
    mean(delta, 2), ...
    std(delta, 0, 2), ...
    'VariableNames', { ...
        'recording', ...
        'nEpochsOpen', ...
        'nEpochsClosed', ...
        'nMatched', ...
        'originalDifference', ...
        'matchedOpen', ...
        'matchedClosed', ...
        'matchedDifference', ...
        'resamplingSD'});

%% Paired inference: one observation per participant

rng(seed);

test = paired_signflip_test( ...
    R.matchedDifference, ...
    cfg.stats.graph.nPermutations);

originalMean = mean(R.originalDifference);
matchedMean = mean(R.matchedDifference);

dz = matchedMean / std(R.matchedDifference);

fprintf('\n== Matched-epoch sensitivity ==\n');
fprintf('Participants: %d\n', nSubjects);
fprintf('Repetitions: %d\n', nDraws);
fprintf('Original mean difference: %+.6f\n', originalMean);
fprintf('Matched mean difference:  %+.6f\n', matchedMean);
fprintf('Paired Cohen''s dz: %.4f\n', dz);
fprintf('Sign-flip p: %.6f\n', test.pPermutation);
fprintf('Positive differences: %d/%d\n', ...
    sum(R.matchedDifference > 0), nSubjects);

%% Save separately from the original results

out.participants = R;
out.test = test;
out.matchedOpen = matchedA;
out.matchedClosed = matchedB;
out.drawDifferences = delta;
out.seed = seed;
out.nDraws = nDraws;

saveDir = fullfile(deriv, 'sensitivity');

if ~isfolder(saveDir)
    mkdir(saveDir);
end

writetable(R, fullfile(saveDir, 'matched_epochs.csv'));

save(fullfile(saveDir, 'matched_epochs.mat'), 'out');

end


%% Local helper: estimate connectivity on selected epochs

function value = subset_estimate(cfg, rec, selected, condition)

EEG = rec.EEG;
EEG.data = EEG.data(:,:,selected);

labels.condition = rec.labels.condition(selected);
labels.transition = rec.labels.transition(selected);

conn = compute_connectivity(cfg, EEG, labels);

value = mean_alpha_dwpli(conn, condition);

end


%% Local helper: reproduce the primary alpha endpoint

function value = mean_alpha_dwpli(conn, condition)

alpha = strcmp(conn.bandNames, 'alpha');
assert(nnz(alpha) == 1);

idx = find(strcmp({conn.results.label}, condition));
assert(numel(idx) == 1);
assert(~conn.results(idx).skipped);

W = conn.results(idx).dwpli(:,:,alpha);

pairs = triu(true(size(W,1)), 1);

value = mean(W(pairs));

end
