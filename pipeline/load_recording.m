function rec = load_recording(cfg, recordingId)
%LOAD_RECORDING Load and concatenate the part files of one recording.
%
%   rec = load_recording(cfg, recordingId)
%
% Returns
%   rec.id             recording identifier (the folder name)
%   rec.data           selected data channels, channels x samples
%   rec.trigger        the trigger row, 1 x samples
%   rec.srate          sampling rate, Hz
%   rec.channelLabels  labels of the selected data channels
%   rec.partBoundaries first sample of each part after the first
%   rec.partFiles      part files in the order used
%
% Long sessions often come in several parts. They're joined here, and the
% joins go in rec.partBoundaries: a join is a discontinuity, so nothing
% should filter across it and no epoch should span one.
%
% Parts are sorted by the number in their name, so part 10 comes after
% part 9, not after part 1.

folder = fullfile(cfg.paths.raw, recordingId);
if ~isfolder(folder)
    error('load_recording:missingFolder', 'Recording folder not found: %s', folder);
end

listing = dir(fullfile(folder, ['*' cfg.recording.partPattern '*.mat']));
listing = listing(~[listing.isdir]);
if isempty(listing)
    error('load_recording:noParts', ...
          'No part files matching *%s*.mat in %s', cfg.recording.partPattern, folder);
end

% order by the number that follows the part pattern
partNumber = nan(numel(listing), 1);
for k = 1:numel(listing)
    token = regexp(listing(k).name, [cfg.recording.partPattern '(\d+)'], 'tokens', 'once');
    if isempty(token)
        error('load_recording:unnumberedPart', ...
              'Part file %s does not carry a number after "%s".', ...
              listing(k).name, cfg.recording.partPattern);
    end
    partNumber(k) = str2double(token{1});
end
[~, order] = sort(partNumber);
listing = listing(order);

parts     = cell(1, numel(listing));
partSizes = zeros(1, numel(listing));
srate     = [];
labels    = {};
hasLabels = false;

for k = 1:numel(listing)
    file = fullfile(folder, listing(k).name);
    loaded = load(file);

    if ~isfield(loaded, 'data') || ~isfield(loaded, 'srate')
        error('load_recording:badFile', ...
              '%s must contain the variables "data" and "srate".', file);
    end

    chunk = squeeze(double(loaded.data));
    if ~ismatrix(chunk)
        error('load_recording:badShape', ...
              'Data in %s is not 2-D after squeezing (size %s).', ...
              file, mat2str(size(chunk)));
    end

    if isempty(srate)
        srate = double(loaded.srate);
    elseif double(loaded.srate) ~= srate
        error('load_recording:srateMismatch', ...
              'Part %s is %g Hz but the recording started at %g Hz.', ...
              listing(k).name, double(loaded.srate), srate);
    end

    if k > 1 && size(chunk, 1) ~= size(parts{1}, 1)
        error('load_recording:channelMismatch', ...
              'Part %s has %d rows, the first part has %d.', ...
              listing(k).name, size(chunk, 1), size(parts{1}, 1));
    end

    partHasLabels = isfield(loaded, 'labels') && ~isempty(loaded.labels);
    partLabels = {};
    if partHasLabels
        partLabels = cellstr(loaded.labels);
        partLabels = partLabels(:);
        if numel(partLabels) ~= size(chunk, 1)
            error('load_recording:labelCountMismatch', ...
                  'Part %s must label every stored row, including the trigger.', listing(k).name);
        end
    end
    if k == 1
        hasLabels = partHasLabels;
        labels = partLabels;
    elseif partHasLabels ~= hasLabels || ~isequal(partLabels, labels)
        error('load_recording:labelMismatch', ...
              ['Part %s has different row labels or label availability. ' ...
               'All parts must use identical channel order and labels.'], listing(k).name);
    end

    parts{k}     = chunk;
    partSizes(k) = size(chunk, 2);
end

if ~isempty(cfg.recording.expectedSrate) && srate ~= cfg.recording.expectedSrate
    error('load_recording:srateMismatch', ...
          '%s is %g Hz but cfg.recording.expectedSrate is %g Hz.', ...
          recordingId, srate, cfg.recording.expectedSrate);
end

full = [parts{:}];
nRows = size(full, 1);

% ---- channel selection --------------------------------------------------
dataRows = cfg.recording.dataChannels;
if isempty(dataRows)
    dataRows = setdiff(1:nRows, cfg.recording.triggerChannel);
end
dataRows = setdiff(dataRows, cfg.recording.excludeChannels, 'stable');

if any(dataRows < 1) || any(dataRows > nRows)
    error('load_recording:badChannelSelection', ...
          'cfg.recording.dataChannels refers to rows outside 1..%d in %s.', ...
          nRows, recordingId);
end
if isempty(cfg.recording.triggerChannel) || cfg.recording.triggerChannel > nRows
    error('load_recording:badTriggerChannel', ...
          'cfg.recording.triggerChannel must be a row index within 1..%d.', nRows);
end

rec.id             = recordingId;
rec.data           = full(dataRows, :);
rec.trigger        = full(cfg.recording.triggerChannel, :);
rec.srate          = srate;
rec.partBoundaries = cumsum(partSizes(1:end-1)) + 1;
rec.partFiles      = {listing.name};
rec.nSamples       = size(full, 2);

if numel(labels) >= max(dataRows)
    rec.channelLabels = labels(dataRows);
else
    rec.channelLabels = arrayfun(@(k) sprintf('E%d', k), dataRows, ...
                                 'UniformOutput', false);
end

if cfg.verbose
    fprintf('  loaded %s: %d channels, %d parts, %.1f min at %g Hz\n', ...
            recordingId, numel(dataRows), numel(listing), ...
            rec.nSamples / srate / 60, srate);
end

end
