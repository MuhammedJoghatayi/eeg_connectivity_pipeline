function [events, info] = extract_events(cfg, rec)
%EXTRACT_EVENTS Reconstruct experimental events from the trigger channel.
%
%   [events, info] = extract_events(cfg, rec)
%
% Returns
%   events  table with one row per detected event:
%             sample   onset sample in the concatenated recording
%             timeSec  onset time in seconds
%             code     decoded trigger value
%             kind     'trialOnset' | 'trialOffset' | 'blockStart' |
%                      'pause' | 'unmapped'
%             label    readable name from the encoding
%             task     task attribute of a trial onset ('' otherwise)
%             block    block attribute of a block start ('' otherwise)
%   info    struct with
%             encoding                 name of the encoding used
%             exposureBoundarySample   sample where the second phase begins
%             exposureGapSec           duration of the pause that defined it
%             blocks                   table of block intervals with phases
%             nUnmapped                events whose code is not in the map
%             findings                 cellstr of quality observations
%
% Trigger decoding is the most study-specific part of the pipeline, so it
% all lives in this file: pulse detection, code decoding, the exposure
% boundary and block segmentation are the local functions below.
%
% Nothing is discarded here. Unmapped codes are counted and reported, since
% you can't fully trust a trigger stream.

encoding = resolve_encoding(cfg, rec.id);
events   = detect_and_decode(cfg, rec, encoding);

findings = {};

nUnmapped = sum(strcmp(events.kind, 'unmapped'));
if nUnmapped > 0
    codes = unique(events.code(strcmp(events.kind, 'unmapped')));
    findings{end+1} = sprintf('%d event(s) carried codes outside the encoding (%s).', ...
                              nUnmapped, mat2str(codes(:)'));
end

onsets = events.sample(strcmp(events.kind, 'trialOnset'));
if numel(onsets) > 1
    intervalsMs = diff(onsets) / rec.srate * 1000;
    tooFast = sum(intervalsMs < cfg.events.minIntervalMs);
    if tooFast > 0
        findings{end+1} = sprintf( ...
            '%d trial interval(s) shorter than %g ms (shortest %.1f ms).', ...
            tooFast, cfg.events.minIntervalMs, min(intervalsMs));
    end
end

[boundarySample, gapSec, boundaryNote] = find_exposure_boundary(cfg, rec, events);
if ~isempty(boundaryNote)
    findings{end+1} = boundaryNote;
end

blocks = segment_blocks(cfg, rec, events, boundarySample);

info.encoding               = encoding.name;
info.exposureBoundarySample = boundarySample;
info.exposureGapSec         = gapSec;
info.blocks                 = blocks;
info.nUnmapped              = nUnmapped;
info.findings               = findings(:);

if cfg.verbose
    fprintf('  events: %d total, %d trial onsets, %d blocks\n', ...
            height(events), numel(onsets), height(blocks));
    if ~isnan(boundarySample)
        fprintf('  exposure boundary at sample %d (%.1f s pause)\n', ...
                boundarySample, gapSec);
    end
    for k = 1:numel(findings)
        fprintf('  ! %s\n', findings{k});
    end
end

end

% =========================================================================

function encoding = resolve_encoding(cfg, recordingId)
% Pick the trigger encoding for this recording. Each encoding lists the
% recordings it covers, so recording-specific rules live in the config,
% not in if-branches here.

encodings = cfg.events.encodings;
fallback = [];

for k = 1:numel(encodings)
    appliesTo = cellstr(encodings(k).appliesTo);
    if any(strcmp(appliesTo, recordingId))
        encoding = encodings(k);
        return;
    end
    if any(strcmp(appliesTo, 'default')) && isempty(fallback)
        fallback = k;
    end
end

if isempty(fallback)
    error('extract_events:noEncoding', ...
          ['No trigger encoding applies to "%s" and none is marked ' ...
           '{''default''}.'], recordingId);
end
encoding = encodings(fallback);

end

% -------------------------------------------------------------------------

function events = detect_and_decode(cfg, rec, encoding)
% Group the trigger channel into events and decode each one.
%
% Pulses closer together than the refractory interval belong to one event:
% trigger lines often stutter as the bits settle. The code is read as the
% largest value in the decode window after the onset, since a parallel port
% can be caught mid-transition.

trigger = double(rec.trigger(:)');
refractory = max(1, round(cfg.events.refractoryMs / 1000 * rec.srate));
decodeWin  = max(1, round(cfg.events.decodeWindowMs / 1000 * rec.srate));

active = find(trigger ~= 0);
if isempty(active)
    error('extract_events:noTriggers', ...
          'The trigger channel of %s contains no non-zero samples.', rec.id);
end

isOnset = [true, diff(active) > refractory];
onsetSamples = active(isOnset)';

nEvents = numel(onsetSamples);
code  = zeros(nEvents, 1);
for k = 1:nEvents
    window = trigger(onsetSamples(k):min(onsetSamples(k) + decodeWin, numel(trigger)));
    window = window(window ~= 0);
    code(k) = round(max(window));
end

% ---- decode against the encoding ---------------------------------------
kind  = repmat({'unmapped'}, nEvents, 1);
label = cell(nEvents, 1);
task  = repmat({''}, nEvents, 1);
block = repmat({''}, nEvents, 1);

for k = 1:nEvents
    label{k} = sprintf('code_%d', code(k));

    hit = find([encoding.trialOnset.code] == code(k), 1);
    if ~isempty(hit)
        kind{k}  = 'trialOnset';
        task{k}  = encoding.trialOnset(hit).task;
        label{k} = sprintf('onset_%s', task{k});
        continue;
    end

    if any(encoding.trialOffset == code(k))
        kind{k}  = 'trialOffset';
        label{k} = 'offset';
        continue;
    end

    hit = find([encoding.blockStart.code] == code(k), 1);
    if ~isempty(hit)
        kind{k}  = 'blockStart';
        block{k} = encoding.blockStart(hit).block;
        label{k} = sprintf('block_%s', block{k});
        continue;
    end

    if any(encoding.pause == code(k))
        kind{k}  = 'pause';
        label{k} = 'pause';
    end
end

events = table(onsetSamples, (onsetSamples - 1) / rec.srate, code, kind, label, task, block, ...
               'VariableNames', {'sample', 'timeSec', 'code', 'kind', 'label', 'task', 'block'});

end

% -------------------------------------------------------------------------

function [boundarySample, gapSec, note] = find_exposure_boundary(cfg, rec, events)
% Find the sample where the second phase starts.
%
% In 'gap' mode the boundary is the longest pause that runs from a pause
% marker to the next block start and lasts at least
% cfg.design.exposure.minGapSec. No qualifying gap is an error: falling
% back to the largest gap would split the phases at an ordinary pause, and
% the labels would look fine but be wrong.

note = '';

if numel(cfg.design.phaseLabels) < 2
    boundarySample = NaN;
    gapSec = NaN;
    return;
end
if numel(cfg.design.phaseLabels) > 2
    error('extract_events:tooManyPhases', ...
          ['%d phase labels are configured. This pipeline splits a recording ' ...
           'into at most two phases; supply explicit boundaries in code if ' ...
           'your design has more.'], numel(cfg.design.phaseLabels));
end

switch lower(cfg.design.exposure.mode)
    case 'sample'
        boundarySample = cfg.design.exposure.sample;
        if isempty(boundarySample)
            error('extract_events:noBoundarySample', ...
                  'cfg.design.exposure.mode is ''sample'' but no sample is given.');
        end
        boundarySample = boundarySample(1);
        gapSec = NaN;

    case 'marker'
        hit = find(strcmp(events.label, cfg.design.exposure.markerLabel), 1);
        if isempty(hit)
            error('extract_events:noBoundaryMarker', ...
                  'No event labeled "%s" was found in %s.', ...
                  cfg.design.exposure.markerLabel, rec.id);
        end
        boundarySample = events.sample(hit);
        gapSec = NaN;

    case 'gap'
        isPause = strcmp(events.kind, 'pause');
        isBlock = strcmp(events.kind, 'blockStart');
        markerIdx = find(isPause | isBlock);

        if numel(markerIdx) < 2
            error('extract_events:noMarkers', ...
                  ['%s has fewer than two pause/block markers, so the exposure ' ...
                   'boundary cannot be located from gaps. Use exposure.mode ' ...
                   '''marker'' or ''sample'' for this dataset.'], rec.id);
        end

        candidateGap    = [];
        candidateSample = [];
        for k = 1:(numel(markerIdx) - 1)
            here = markerIdx(k);
            next = markerIdx(k + 1);
            if isPause(here) && isBlock(next)
                candidateGap(end+1)    = (events.sample(next) - events.sample(here)) / rec.srate; %#ok<AGROW>
                candidateSample(end+1) = events.sample(next); %#ok<AGROW>
            end
        end

        qualifying = candidateGap >= cfg.design.exposure.minGapSec;
        if ~any(qualifying)
            if isempty(candidateGap)
                detail = 'no pause -> block-start interval exists at all';
            else
                detail = sprintf('the longest is %.1f s', max(candidateGap));
            end
            error('extract_events:noExposureBoundary', ...
                  ['No pause -> block-start interval in %s reaches the required ' ...
                   '%g s (%s). Fix the criterion, or set cfg.design.exposure.mode ' ...
                   'to ''marker'' or ''sample'' and give the boundary explicitly. ' ...
                   'The pipeline does not guess a boundary.'], ...
                  rec.id, cfg.design.exposure.minGapSec, detail);
        end

        candidateGap(~qualifying) = -Inf;
        [gapSec, best] = max(candidateGap);
        boundarySample = candidateSample(best);

        if sum(qualifying) > 1
            note = sprintf( ...
                ['%d intervals reached the %g s exposure criterion; the longest ' ...
                 '(%.1f s) was used. Verify the phase split for this recording.'], ...
                sum(qualifying), cfg.design.exposure.minGapSec, gapSec);
        end

    otherwise
        error('extract_events:badExposureMode', ...
              'Unknown cfg.design.exposure.mode "%s".', cfg.design.exposure.mode);
end

if boundarySample < 1 || boundarySample > rec.nSamples
    error('extract_events:boundaryOutsideRecording', ...
          'The exposure boundary (sample %g) lies outside %s.', boundarySample, rec.id);
end

end

% -------------------------------------------------------------------------

function blocks = segment_blocks(cfg, rec, events, boundarySample)
% Build the block intervals. Each block start opens an interval that runs to
% the next block start, the last one to the end of the recording.
%
% Markers repeated within cfg.events.duplicateMarkerMs are collapsed: a
% doubled marker would otherwise open a zero-length block and shift every
% interval after it.

idx = find(strcmp(events.kind, 'blockStart'));
if isempty(idx)
    blocks = table(zeros(0,1), zeros(0,1), cell(0,1), cell(0,1), cell(0,1), ...
                   'VariableNames', {'startSample', 'endSample', 'block', ...
                                     'expectedTask', 'phase'});
    return;
end

tolerance = cfg.events.duplicateMarkerMs / 1000 * rec.srate;
keep = true(numel(idx), 1);
lastKept = 1;
for k = 2:numel(idx)
    if (events.sample(idx(k)) - events.sample(idx(lastKept))) < tolerance
        keep(k) = false;
    else
        lastKept = k;
    end
end
idx = idx(keep);

encoding = resolve_encoding(cfg, rec.id);

nBlocks = numel(idx);
startSample  = events.sample(idx);
endSample    = [startSample(2:end) - 1; rec.nSamples];
blockLabel   = events.block(idx);
expectedTask = repmat({''}, nBlocks, 1);
phase        = repmat(cfg.design.phaseLabels(1), nBlocks, 1);

for k = 1:nBlocks
    hit = find(strcmp({encoding.blockStart.block}, blockLabel{k}), 1);
    if ~isempty(hit) && isfield(encoding.blockStart, 'expectedTask')
        expectedTask{k} = encoding.blockStart(hit).expectedTask;
    end
    if ~isnan(boundarySample) && startSample(k) >= boundarySample
        phase{k} = cfg.design.phaseLabels{2};
    end
end

blocks = table(startSample, endSample, blockLabel, expectedTask, phase, ...
               'VariableNames', {'startSample', 'endSample', 'block', ...
                                 'expectedTask', 'phase'});

end
