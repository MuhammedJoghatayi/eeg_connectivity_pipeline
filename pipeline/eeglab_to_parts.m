function info = eeglab_to_parts(cfg, EEG, recordingId, options)
%EEGLAB_TO_PARTS Write a continuous EEGLAB dataset as run_pipeline input.
%
%   info = eeglab_to_parts(cfg, EEG, recordingId)
%   info = eeglab_to_parts(cfg, EEG, recordingId, options)
%
% Takes any continuous EEGLAB dataset (from pop_loadset, or any format an
% EEGLAB import plugin reads) and writes what load_recording expects:
%   <cfg.paths.raw>/<recordingId>/<recordingId><partPattern><n>.mat
% each holding data (EEG channels plus one trigger row), srate and labels.
%
%   - 'boundary' events split the recording into parts, so the pipeline
%     knows where the discontinuities are.
%   - Every other event becomes a one-sample pulse on the trigger row. A
%     numeric type, or a text type such as '11', is used as the code.
%     Map other types with options.codeMap, leave them out with
%     options.ignore. Any type left over is an error.
%   - Events too close for extract_events to tell apart (given
%     cfg.events.refractoryMs and decodeWindowMs) are an error, not merged.
%
% OPTIONS
%   codeMap  n x 2 cell of {type, code}, e.g. {'S  1', 1; 'S  2', 2}
%   ignore   cellstr of event types to leave out
%
% Returns
%   info.files           the part files written
%   info.nChannels       EEG channels, trigger excluded
%   info.triggerChannel  row of the trigger (nChannels + 1)
%   info.srate           sampling rate, Hz
%   info.nEvents         pulses written
%   info.codes           the distinct codes written
%
% Then set cfg.recording.dataChannels = 1:info.nChannels,
% cfg.recording.triggerChannel = info.triggerChannel and
% cfg.recording.expectedSrate = info.srate, and describe the codes in
% cfg.events.encodings.

if nargin < 4 || isempty(options)
    options = struct();
end
if ~isfield(options, 'codeMap') || isempty(options.codeMap)
    options.codeMap = cell(0, 2);
end
if ~isfield(options, 'ignore')
    options.ignore = {};
end

% ---- check everything before writing anything ---------------------------
if ~isstruct(EEG) || ~isfield(EEG, 'data') || ~isfield(EEG, 'srate') || ~isfield(EEG, 'event')
    error('eeglab_to_parts:badInput', 'EEG must be an EEGLAB dataset with data, srate and event.');
end
if ~isnumeric(EEG.data)
    error('eeglab_to_parts:badInput', ...
          'EEG.data must be loaded in memory, not a file name; load the dataset with its data.');
end
if ndims(EEG.data) ~= 2 || (isfield(EEG, 'trials') && ~isempty(EEG.trials) && EEG.trials > 1)
    error('eeglab_to_parts:notContinuous', ...
          'EEG must be continuous (channels x samples); this dataset is epoched.');
end
if size(options.codeMap, 2) ~= 2
    error('eeglab_to_parts:badCodeMap', 'options.codeMap must be an n x 2 cell of {type, code}.');
end

recordingId = char(recordingId);
pattern = ['^' regexptranslate('wildcard', cfg.recording.folderPattern) '$'];
if isempty(regexp(recordingId, pattern, 'once'))
    error('eeglab_to_parts:folderPattern', ...
          ['run_pipeline only reads folders matching cfg.recording.folderPattern ' ...
           '("%s"), so "%s" would be skipped. Rename it or change the pattern.'], ...
          cfg.recording.folderPattern, recordingId);
end

folder = fullfile(cfg.paths.raw, recordingId);
if ~isempty(dir(fullfile(folder, ['*' cfg.recording.partPattern '*.mat'])))
    error('eeglab_to_parts:existingParts', ...
          '%s already has part files. Delete them or use another folder.', folder);
end

[nChannels, nSamples] = size(EEG.data);

labels = {};
if isfield(EEG, 'chanlocs') && ~isempty(EEG.chanlocs)
    labels = {EEG.chanlocs.labels};
    if numel(labels) ~= nChannels || any(cellfun(@isempty, labels))
        error('eeglab_to_parts:badLabels', ...
              'EEG.chanlocs must give a label for every one of the %d channels.', nChannels);
    end
end

% ---- events -------------------------------------------------------------
events = EEG.event;
if isempty(events)
    error('eeglab_to_parts:noEvents', '%s has no events to put on the trigger row.', recordingId);
end
types = cell(1, numel(events));
latency = nan(1, numel(events));
for k = 1:numel(events)
    types{k} = type_text(events(k).type);
    if isempty(events(k).latency) || ~isfinite(events(k).latency)
        error('eeglab_to_parts:badLatency', 'Event %d has no usable latency.', k);
    end
    latency(k) = events(k).latency;
end

isBoundary = strcmp(types, 'boundary');
use = ~isBoundary & ~ismember(types, options.ignore);

code = nan(1, numel(events));
for k = find(use)
    hit = find(strcmp(options.codeMap(:, 1), types{k}), 1);
    if isempty(hit)
        code(k) = str2double(types{k});
    else
        code(k) = options.codeMap{hit, 2};
    end
end
bad = use & ~(isfinite(code) & code > 0 & code == round(code));
if any(bad)
    names = unique(types(bad));
    error('eeglab_to_parts:unmappedType', ...
          ['Event type(s) %s have no positive integer code. Add them to ' ...
           'options.codeMap, or to options.ignore to leave them out.'], ...
          strjoin(strcat('"', names(:)', '"'), ', '));
end

sample = round(latency(use));
code = code(use);
if isempty(sample)
    error('eeglab_to_parts:noEvents', 'No events are left to write after options.ignore.');
end
if any(sample < 1 | sample > nSamples)
    error('eeglab_to_parts:latencyOutOfRange', ...
          'Event latencies must fall within samples 1..%d.', nSamples);
end
[sample, order] = sort(sample);
code = code(order);

% extract_events merges pulses closer than its refractory interval and reads
% the code as the max over its decode window. One-sample pulses come back
% exactly only if onsets are more than max(refractory, window) samples apart.
refractory = max(1, round(cfg.events.refractoryMs / 1000 * EEG.srate));
decodeWin  = max(1, round(cfg.events.decodeWindowMs / 1000 * EEG.srate));
minGap = max(refractory, decodeWin);
gaps = diff(sample);
tooClose = find(gaps <= minGap, 1);
if ~isempty(tooClose)
    error('eeglab_to_parts:eventsTooClose', ...
          ['Events at samples %d and %d are %d sample(s) apart; extract_events ' ...
           'needs more than %d at these settings. Leave one type out with options.ignore.'], ...
          sample(tooClose), sample(tooClose + 1), gaps(tooClose), minGap);
end

% ---- parts --------------------------------------------------------------
% A boundary sits between two samples (latency k + 0.5), so the part ends at
% sample k. Boundaries at the very start or end don't split anything.
cuts = floor(latency(isBoundary));
cuts = unique(cuts(cuts >= 1 & cuts < nSamples));
edges = [0, cuts, nSamples];

trigger = zeros(1, nSamples);
trigger(sample) = code;

if ~isfolder(folder)
    mkdir(folder);
end
files = cell(1, numel(edges) - 1);
for p = 1:numel(files)
    idx = (edges(p) + 1):edges(p + 1);
    payload = struct();
    payload.data  = [EEG.data(:, idx); trigger(idx)];
    payload.srate = EEG.srate;
    if ~isempty(labels)
        payload.labels = [labels, {'TRIGGER'}];
    end
    files{p} = fullfile(folder, sprintf('%s%s%d.mat', recordingId, cfg.recording.partPattern, p));
    % v7.3, so a long high-density recording over 2 GB still saves (with v7,
    % MATLAB skips the variable and only warns)
    save(files{p}, '-struct', 'payload', '-v7.3');
end

info.files          = files;
info.nChannels      = nChannels;
info.triggerChannel = nChannels + 1;
info.srate          = EEG.srate;
info.nEvents        = numel(sample);
info.codes          = unique(code);

if cfg.verbose
    fprintf('%s: %d part(s), %d channels + trigger (row %d), %d events, codes %s\n', ...
            recordingId, numel(files), nChannels, info.triggerChannel, ...
            info.nEvents, mat2str(info.codes));
end

end

% -------------------------------------------------------------------------

function text = type_text(type)
% EEGLAB event types are numbers or text, depending on the importer.

if isnumeric(type) && isscalar(type)
    text = num2str(type);
elseif ischar(type) || (isstring(type) && isscalar(type))
    text = char(type);
else
    error('eeglab_to_parts:badType', 'Event types must be a number or text.');
end

end