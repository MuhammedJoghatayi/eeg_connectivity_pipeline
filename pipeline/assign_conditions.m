function [trials, summary] = assign_conditions(cfg, rec, events, info)
%ASSIGN_CONDITIONS Label trial onsets with phase, block and condition.
%
%   [trials, summary] = assign_conditions(cfg, rec, events, info)
%
% Returns
%   trials   table with one row per trial onset:
%              sample, timeSec, task, block, blockIndex, phase,
%              condition, transition, transitionCondition, valid, note
%   summary  struct with counts and the per-condition trial table
%
% Three rules here change the results:
%
% 1. A trial before the first block marker is invalid. Its block is
%    unknown, so it isn't assigned to the first one.
%
% 2. Block markers win. If a trial doesn't match its block's declared task,
%    the whole block is marked invalid for QC review. Block labels are kept
%    as declared; the task sequence isn't used to guess a mixed block.
%
% 3. A trial counts as a switch or a repetition only if the trial right
%    before it is valid, in the same block, and at most
%    cfg.design.transition.maxGapSec earlier. Otherwise (first trial of a
%    block, invalid predecessor, long pause) it stays unclassified: calling
%    it a repetition would mix task-set start-up into the repetition
%    condition, and that's the comparison the analysis depends on.

onsetRows = strcmp(events.kind, 'trialOnset');
nTrials   = sum(onsetRows);

if nTrials == 0
    error('assign_conditions:noTrials', 'No trial onsets were decoded in %s.', rec.id);
end
if height(info.blocks) == 0
    error('assign_conditions:noBlocks', ...
          ['No block-start markers were decoded in %s, so trials cannot be ' ...
           'assigned to blocks or conditions. Check cfg.events.encodings.'], rec.id);
end

sample  = events.sample(onsetRows);
timeSec = events.timeSec(onsetRows);
task    = events.task(onsetRows);

block               = repmat({''}, nTrials, 1);
blockIndex          = nan(nTrials, 1);
phase               = repmat({''}, nTrials, 1);
condition           = repmat({''}, nTrials, 1);
transition          = repmat({''}, nTrials, 1);
transitionCondition = repmat({''}, nTrials, 1);
valid               = true(nTrials, 1);
note                = repmat({''}, nTrials, 1);
taskContradiction   = false(nTrials, 1);

blocks = info.blocks;
boundary = info.exposureBoundarySample;

% ---- phase, block, condition -------------------------------------------
for k = 1:nTrials
    if isnan(boundary) || sample(k) < boundary
        phase{k} = cfg.design.phaseLabels{1};
    else
        phase{k} = cfg.design.phaseLabels{2};
    end

    inBlock = find(sample(k) >= blocks.startSample & sample(k) <= blocks.endSample, 1);

    if isempty(inBlock)
        valid(k) = false;
        if sample(k) < blocks.startSample(1)
            note{k} = 'before_first_block_marker';
        else
            note{k} = 'outside_block_intervals';
        end
        continue;
    end

    blockIndex(k) = inBlock;
    thisBlock = blocks.block{inBlock};

    if ~strcmp(blocks.phase{inBlock}, phase{k})
        note{k} = add_note(note{k}, 'trial_and_block_phase_disagree');
    end

    expected = blocks.expectedTask{inBlock};
    if ~isempty(expected) && ~isempty(task{k}) && ~strcmp(expected, task{k})
        taskContradiction(k) = true;
        note{k} = add_note(note{k}, 'task_contradicts_block_marker');
    end

    block{k} = thisBlock;

    if ~any(strcmp(cfg.design.blockLabels, thisBlock))
        valid(k) = false;
        note{k} = add_note(note{k}, 'block_not_in_cfg_design_blockLabels');
        continue;
    end

    condition{k} = sprintf(cfg.design.conditionFormat, phase{k}, thisBlock);
end

% Invalidate the entire inconsistent block before classifying transitions,
% including trials before the contradiction and matching trials after it.
inconsistentBlocks = unique(blockIndex(taskContradiction));
inconsistentTrials = ismember(blockIndex, inconsistentBlocks);
valid(inconsistentTrials) = false;
condition(inconsistentTrials) = {''};
for k = find(inconsistentTrials)'
    note{k} = add_note(note{k}, 'inconsistent_block_task_content');
end

% ---- switch / repetition ------------------------------------------------
if cfg.design.transition.enabled
    maxGapSamples = cfg.design.transition.maxGapSec * rec.srate;
    inTarget = ismember(block, cfg.design.transition.blocks);

    for k = 1:nTrials
        if ~inTarget(k) || ~valid(k)
            continue;
        end

        reason = predecessor_problem(k, inTarget, valid, blockIndex, phase, task, ...
                                     sample, maxGapSamples);
        if ~isempty(reason)
            note{k} = add_note(note{k}, reason);
            continue;
        end

        if strcmp(task{k}, task{k - 1})
            transition{k} = cfg.design.transition.repeatLabel;
        else
            transition{k} = cfg.design.transition.switchLabel;
        end
        transitionCondition{k} = sprintf(cfg.design.transition.conditionFormat, ...
                                         phase{k}, transition{k});
    end
end

trials = table(sample, timeSec, task, block, blockIndex, phase, condition, ...
               transition, transitionCondition, valid, note);

% ---- summary ------------------------------------------------------------
labels = [condition(valid); transitionCondition(valid)];
labels = labels(~cellfun(@isempty, labels));
[uniqueLabels, ~, groupIdx] = unique(labels);
if isempty(groupIdx)
    counts = zeros(0, 1);
else
    counts = accumarray(groupIdx, 1);
end

summary.nOnsets        = nTrials;
summary.nValid         = sum(valid);
summary.nBeforeBlock   = sum(strcmp(note, 'before_first_block_marker'));
summary.nInconsistentBlocks = numel(inconsistentBlocks);
summary.inconsistentBlockIndices = inconsistentBlocks;
summary.nInconsistentTrials = sum(inconsistentTrials);
summary.nUnclassified  = sum(strcmp(transition, '') & ismember(block, cfg.design.transition.blocks) & valid);
summary.conditionCounts = table(uniqueLabels, counts, ...
                                'VariableNames', {'condition', 'nTrials'});

if cfg.verbose
    fprintf('  trials: %d onsets, %d valid (%d before the first block marker)\n', ...
            summary.nOnsets, summary.nValid, summary.nBeforeBlock);
    if summary.nInconsistentBlocks > 0
        fprintf('  ! %d block(s) contradict their task markers: %d trials invalid for QC review\n', ...
                summary.nInconsistentBlocks, summary.nInconsistentTrials);
    end
    for k = 1:height(summary.conditionCounts)
        fprintf('    %-26s %d\n', summary.conditionCounts.condition{k}, ...
                summary.conditionCounts.nTrials(k));
    end
end

end

% =========================================================================

function reason = predecessor_problem(k, inTarget, valid, blockIndex, phase, task, ...
                                      sample, maxGapSamples)
% Why trial k cannot be compared with the trial before it, if it cannot.

reason = '';

if k == 1
    reason = 'no_predecessor_first_trial';
    return;
end
if ~inTarget(k - 1) || ~valid(k - 1)
    reason = 'predecessor_not_analysable';
    return;
end
if blockIndex(k) ~= blockIndex(k - 1)
    reason = 'predecessor_in_other_block';
    return;
end
if ~strcmp(phase{k}, phase{k - 1})
    reason = 'predecessor_in_other_phase';
    return;
end
if (sample(k) - sample(k - 1)) > maxGapSamples
    reason = 'predecessor_gap_too_long';
    return;
end
if isempty(task{k}) || isempty(task{k - 1})
    reason = 'task_unknown';
end

end

% -------------------------------------------------------------------------

function note = add_note(note, extra)

if isempty(note)
    note = extra;
else
    note = [note ';' extra];
end

end
