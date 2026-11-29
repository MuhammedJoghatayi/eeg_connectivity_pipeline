function qc = evaluate_subject_qc(cfg, metrics)
%EVALUATE_SUBJECT_QC Decide whether a recording enters the group analysis.
%
%   qc = evaluate_subject_qc(cfg, metrics)
%
% METRICS is a struct holding whatever is known so far; each gate runs only
% if its input is present, so this can be called after preprocessing (when
% only the channel metrics exist) and again after epoching.
%
%   metrics.recording          identifier, for the messages
%   metrics.badChannelFraction fraction of channels removed
%   metrics.componentFraction  fraction of ICs removed
%   metrics.retention          surviving epochs / candidate epochs
%   metrics.conditionCounts    table of condition / nEpochs
%
% Returns
%   qc.include   true if every gate that ran passed
%   qc.reasons   cellstr, one per failed gate
%   qc.checked   cellstr of the gates that ran
%   qc.metrics   the metrics the decision was based on
%
% Exclusion is by criterion only: no recording is named here or anywhere
% else in the repo. Thresholds come from cfg, and each recording's reasons
% are saved with its results.
%
% The thresholds in config_example.m are software defaults.

if ~isfield(metrics, 'recording')
    metrics.recording = '(unnamed)';
end

qc.include = true;
qc.reasons = {};
qc.checked = {};
qc.metrics = metrics;

% ---- channels -----------------------------------------------------------
if isfield(metrics, 'badChannelFraction') && ~isempty(metrics.badChannelFraction)
    qc.checked{end+1} = 'badChannelFraction';
    if metrics.badChannelFraction > cfg.qc.maxBadChannelFraction
        qc.include = false;
        qc.reasons{end+1} = sprintf( ...
            'bad channels %.1f%% exceed the limit of %.1f%%', ...
            100 * metrics.badChannelFraction, 100 * cfg.qc.maxBadChannelFraction);
    end
end

% ---- components ---------------------------------------------------------
if isfield(metrics, 'componentFraction') && ~isempty(metrics.componentFraction)
    qc.checked{end+1} = 'componentFraction';
    if metrics.componentFraction > cfg.qc.maxComponentRejectionFraction
        qc.include = false;
        qc.reasons{end+1} = sprintf( ...
            'artifact components %.1f%% exceed the limit of %.1f%%', ...
            100 * metrics.componentFraction, ...
            100 * cfg.qc.maxComponentRejectionFraction);
    end
end

% ---- epoch retention ----------------------------------------------------
if isfield(metrics, 'retention') && ~isempty(metrics.retention)
    qc.checked{end+1} = 'retention';
    if metrics.retention < cfg.qc.minEpochRetention
        qc.include = false;
        qc.reasons{end+1} = sprintf( ...
            'epoch retention %.1f%% is below the required %.1f%%', ...
            100 * metrics.retention, 100 * cfg.qc.minEpochRetention);
    end
end

% ---- trials per contrast condition --------------------------------------
% Gates only the two conditions the contrast uses; a recording that's thin
% in some other condition is still fine for this contrast.
if isfield(metrics, 'conditionCounts') && ~isempty(metrics.conditionCounts)
    qc.checked{end+1} = 'minTrialsPerCondition';
    wanted = {cfg.contrast.condA, cfg.contrast.condB};
    counts = metrics.conditionCounts;

    for k = 1:numel(wanted)
        row = strcmp(counts.condition, wanted{k});
        if ~any(row)
            n = 0;
        else
            n = counts{row, 2};
            n = n(1);
        end
        if n < cfg.qc.minTrialsPerCondition
            qc.include = false;
            qc.reasons{end+1} = sprintf( ...
                '%s has %d epochs, below the required %d', ...
                wanted{k}, n, cfg.qc.minTrialsPerCondition);
        end
    end
end

if isfield(cfg, 'verbose') && cfg.verbose
    if qc.include
        fprintf('  QC: %s included (%d gate(s) checked)\n', ...
                metrics.recording, numel(qc.checked));
    else
        fprintf('  QC: %s EXCLUDED - %s\n', ...
                metrics.recording, strjoin(qc.reasons, '; '));
    end
end

end
