function [EEG, epochInfo] = clean_and_epoch(cfg, EEG, trials)
%CLEAN_AND_EPOCH Remove artifact components, epoch, and reject bad epochs.
%
%   [EEG, epochInfo] = clean_and_epoch(cfg, EEG, trials)
%
% Steps, in order:
%   1. flag components with ICLabel and subtract them
%   2. interpolate the channels that bad-channel detection removed
%   3. average reference
%   4. epoch around the trial onsets
%   5. reject epochs on amplitude, joint probability and kurtosis
%   6. count the surviving epochs per condition
%
% Interpolate before re-referencing: an average reference over a montage
% with holes is pulled toward the side where channels are missing.
%
% If ICLabel flags too large a share of components, evaluate_subject_qc
% reports it as a QC finding. A recording that's mostly artifact gets
% excluded, not trimmed: components aren't put back to hit a quota.
%
% Epoch bookkeeping uses one explicit denominator:
%   nTrialEvents      valid trial onsets inserted into the continuous data
%   nCandidateEpochs  epochs pop_epoch could actually cut (the window fits,
%                     no boundary inside) - this is the denominator
%   nFinalEpochs      epochs surviving artifact rejection
%   retention         nFinalEpochs / nCandidateEpochs
%   availability      nCandidateEpochs / nTrialEvents (reported, not gated)

findings = {};

% ---- 1. components ------------------------------------------------------
[rejectIdx, componentFraction] = select_components(cfg, EEG);
nComponents = size(EEG.icaweights, 1);

excessive = componentFraction > cfg.qc.maxComponentRejectionFraction;
if excessive
    findings{end+1} = sprintf( ...
        ['ICLabel flagged %d of %d components (%.0f%%), above the %.0f%% plausibility ' ...
         'limit. Components were removed as flagged; the recording is marked for ' ...
         'QC review rather than trimmed to the limit.'], ...
        numel(rejectIdx), nComponents, 100 * componentFraction, ...
        100 * cfg.qc.maxComponentRejectionFraction);
end

if ~isempty(rejectIdx)
    EEG = pop_subcomp(EEG, rejectIdx, 0);
end

% ---- 2. interpolation ---------------------------------------------------
nInterpolated = 0;
if isfield(EEG.etc, 'pipeline') && isfield(EEG.etc.pipeline, 'originalChanlocs') ...
        && numel(EEG.etc.pipeline.originalChanlocs) > EEG.nbchan
    nInterpolated = numel(EEG.etc.pipeline.originalChanlocs) - EEG.nbchan;
    EEG = pop_interp(EEG, EEG.etc.pipeline.originalChanlocs, 'spherical');
end

% ---- 3. reference -------------------------------------------------------
EEG = pop_reref(EEG, []);
EEG = eeg_checkset(EEG);

% ---- 4. epoching --------------------------------------------------------
usable = trials.valid & ~cellfun(@isempty, trials.condition);
nTrialEvents = sum(usable);
conditions = unique(trials.condition(usable));

EEG = pop_epoch(EEG, conditions(:)', cfg.epoch.windowSec, 'epochinfo', 'yes');
nCandidateEpochs = EEG.trials;

if nCandidateEpochs == 0
    error('clean_and_epoch:noEpochs', ...
          'No epochs could be extracted with window [%g %g] s.', ...
          cfg.epoch.windowSec(1), cfg.epoch.windowSec(2));
end

if ~isempty(cfg.epoch.baselineSec)
    % Configuration uses seconds; EEGLAB's baseline interval is milliseconds.
    EEG = pop_rmbase(EEG, 1000 * cfg.epoch.baselineSec);
end

% ---- 5. epoch rejection -------------------------------------------------
nAfterAmplitude = nCandidateEpochs;
if ~isempty(cfg.epoch.amplitudeUv)
    EEG = pop_eegthresh(EEG, 1, 1:EEG.nbchan, ...
                        cfg.epoch.amplitudeUv(1), cfg.epoch.amplitudeUv(2), ...
                        cfg.epoch.windowSec(1), cfg.epoch.windowSec(2), 0, 1);
    nAfterAmplitude = EEG.trials;
end

nAfterProbability = nAfterAmplitude;
if ~isempty(cfg.epoch.jointProbSD)
    EEG = pop_jointprob(EEG, 1, 1:EEG.nbchan, ...
                        cfg.epoch.jointProbSD, cfg.epoch.jointProbSD, 0, 1);
    nAfterProbability = EEG.trials;
end

nAfterKurtosis = nAfterProbability;
if ~isempty(cfg.epoch.kurtosisSD)
    EEG = pop_rejkurt(EEG, 1, 1:EEG.nbchan, ...
                      cfg.epoch.kurtosisSD, cfg.epoch.kurtosisSD, 0, 1);
    nAfterKurtosis = EEG.trials;
end

nFinalEpochs = EEG.trials;

% ---- 6. condition counts ------------------------------------------------
[epochCondition, epochTransition] = epoch_labels(EEG);
labels = [epochCondition; epochTransition];
labels = labels(~cellfun(@isempty, labels));
[uniqueLabels, ~, groupIdx] = unique(labels);
counts = accumarray(groupIdx, 1);

epochInfo.nTrialEvents      = nTrialEvents;
epochInfo.nCandidateEpochs  = nCandidateEpochs;
epochInfo.nRejectedAmplitude   = nCandidateEpochs - nAfterAmplitude;
epochInfo.nRejectedProbability = nAfterAmplitude - nAfterProbability;
epochInfo.nRejectedKurtosis    = nAfterProbability - nAfterKurtosis;
epochInfo.nFinalEpochs      = nFinalEpochs;
epochInfo.retention         = nFinalEpochs / nCandidateEpochs;
epochInfo.availability      = nCandidateEpochs / max(nTrialEvents, 1);
epochInfo.nComponents          = nComponents;
epochInfo.nComponentsRejected  = numel(rejectIdx);
epochInfo.componentFraction    = componentFraction;
epochInfo.componentRejectionExcessive = excessive;
epochInfo.nInterpolatedChannels = nInterpolated;
epochInfo.conditionCounts   = table(uniqueLabels, counts, ...
                                    'VariableNames', {'condition', 'nEpochs'});
epochInfo.findings          = findings(:);

EEG.etc.pipeline.epochInfo = epochInfo;
EEG.etc.pipeline.epochCondition  = epochCondition;
EEG.etc.pipeline.epochTransition = epochTransition;

if cfg.verbose
    fprintf('  cleaned: %d/%d components removed, %d channels interpolated\n', ...
            epochInfo.nComponentsRejected, nComponents, nInterpolated);
    fprintf('  epochs: %d candidates, %d kept (%.1f%% retention)\n', ...
            nCandidateEpochs, nFinalEpochs, 100 * epochInfo.retention);
    for k = 1:height(epochInfo.conditionCounts)
        fprintf('    %-26s %d\n', epochInfo.conditionCounts.condition{k}, ...
                epochInfo.conditionCounts.nEpochs(k));
    end
    for k = 1:numel(findings)
        fprintf('  ! %s\n', findings{k});
    end
end

end

% =========================================================================

function [rejectIdx, fraction] = select_components(cfg, EEG)
% Flag components whose ICLabel probability for a configured artifact class
% reaches its threshold.

rejectIdx = [];
fraction  = 0;

if ~isfield(EEG.etc, 'ic_classification') || ...
        ~isfield(EEG.etc.ic_classification, 'ICLabel')
    error('clean_and_epoch:noICLabel', ...
          ['This recording carries no ICLabel classification. Run ' ...
           'preprocess_eeg first, or remove the component-rejection step ' ...
           'deliberately.']);
end

probabilities = EEG.etc.ic_classification.ICLabel.classifications;
classNames    = EEG.etc.ic_classification.ICLabel.classes;
nComponents   = size(probabilities, 1);

flagged = false(nComponents, 1);
for k = 1:numel(cfg.iclabel.classes)
    column = find(strcmpi(classNames, cfg.iclabel.classes{k}), 1);
    if isempty(column)
        error('clean_and_epoch:unknownICLabelClass', ...
              'ICLabel has no class "%s". Available: %s.', ...
              cfg.iclabel.classes{k}, strjoin(classNames, ', '));
    end
    flagged = flagged | probabilities(:, column) >= cfg.iclabel.thresholds(k);
end

rejectIdx = find(flagged);
fraction  = numel(rejectIdx) / nComponents;

end

% -------------------------------------------------------------------------

function [condition, transition] = epoch_labels(EEG)
% Labels come from the time-locking event only. Empty transitions stay empty.

nEpochs = EEG.trials;
condition  = repmat({''}, nEpochs, 1);
transition = repmat({''}, nEpochs, 1);

for e = 1:nEpochs
    epoch = EEG.epoch(e);
    if ~isfield(epoch, 'eventlatency')
        error('clean_and_epoch:noTimeLock', 'Epoch %d has no event latencies.', e);
    end
    latency = epoch.eventlatency;
    if iscell(latency), latency = cell2mat(latency); end
    % pop_epoch rounds to a sample; its locking event can lie half a sample
    % from zero. EEGLAB stores these latencies in milliseconds.
    center = find(abs(latency) <= 500 / EEG.srate + 1e-8);
    if numel(center) ~= 1
        error('clean_and_epoch:ambiguousTimeLock', ...
              'Epoch %d must have exactly one event at time zero; found %d.', ...
              e, numel(center));
    end
    condition{e}  = event_label(epoch, 'eventcondition', center);
    transition{e} = event_label(epoch, 'eventtransitioncondition', center);
    if isempty(condition{e})
        condition{e} = event_label(epoch, 'eventtype', center);
    end
end

end

% -------------------------------------------------------------------------

function value = event_label(epoch, field, index)
% Read this event only; an empty label doesn't fall back to a neighbor.

value = '';
if ~isfield(epoch, field)
    return;
end

content = epoch.(field);
if iscell(content)
    content = content{index};
elseif index ~= 1
    error('clean_and_epoch:badEventLabels', 'Inconsistent epoch field %s.', field);
end
if ischar(content) || (isstring(content) && isscalar(content))
    value = char(content);
end

end
