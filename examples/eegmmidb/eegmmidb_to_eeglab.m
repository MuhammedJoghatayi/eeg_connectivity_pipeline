function EEG = eegmmidb_to_eeglab(dataDir, id)
%EEGMMIDB_TO_EEGLAB Runs 1 and 2 of one EEGMMIDB subject as one EEGLAB dataset.
%
%   EEG = eegmmidb_to_eeglab(dataDir, 'S001')
%
% Reads <dataDir>/<id>/<id>R01.edf (eyes open) and R02.edf (eyes closed),
% joins them and adds the events run_pipeline needs. This is the only
% dataset-specific code; everything after it is the unchanged pipeline.
%
% Events written, as numeric codes for eeglab_to_parts:
%   'boundary'  at the join, so the two runs become two parts
%   99          first sample of run 2: the phase boundary
%   31          block start, 0.25 s into each run
%   11          trial onset, 0.75 s into each run and every 2 s after that
%
% The first onset sits 0.75 s in because the default epoch starts 0.5 s
% before its onset. The last onset leaves 1.5 s before the run ends.
%
% Needs EEGLAB's Biosig plugin (pop_biosig) to read EDF+.

runs = {'R01', 'R02'};
segmentSec    = 2;
blockDelaySec = 0.25;
firstOnsetSec = 0.75;
epochTailSec  = 1.5;      % cfg.epoch.windowSec(2) in config_example

data = [];
events = struct('type', {}, 'latency', {});

for r = 1:numel(runs)
    file = fullfile(dataDir, id, [id runs{r} '.edf']);
    if ~isfile(file)
        error('eegmmidb_to_eeglab:missingFile', 'Cannot find %s.', file);
    end
    part = pop_biosig(file);
    if part.nbchan ~= 64
        error('eegmmidb_to_eeglab:channelCount', ...
              '%s has %d channels; expected 64.', file, part.nbchan);
    end
    assert(numel(part.chanlocs) == part.nbchan && isfield(part.chanlocs, 'labels') ...
        && all(~cellfun('isempty', {part.chanlocs.labels})), ...
        'eegmmidb_to_eeglab:missingLabels', '%s must label every channel.', file);
    if r == 1
        EEG = part;
    elseif part.srate ~= EEG.srate
        error('eegmmidb_to_eeglab:srateMismatch', ...
              '%s: runs 1 and 2 differ in sampling rate.', id);
    else
        assert(isequal({EEG.chanlocs.labels}, {part.chanlocs.labels}), ...
            'eegmmidb_to_eeglab:channelMismatch', ...
            '%s: R01 and R02 must have identical channel labels in the same order.', id);
    end

    runStart = size(data, 2) + 1;
    if r == 2
        events(end + 1) = struct('type', 'boundary', 'latency', runStart - 0.5);
        events(end + 1) = struct('type', 99, 'latency', runStart);
    end
    events(end + 1) = struct('type', 31, ...
                             'latency', runStart + round(blockDelaySec * part.srate));

    firstOnset = runStart + round(firstOnsetSec * part.srate);
    lastOnset  = runStart + part.pnts - 1 - round(epochTailSec * part.srate);
    for onset = firstOnset:round(segmentSec * part.srate):lastOnset
        events(end + 1) = struct('type', 11, 'latency', onset); %#ok<AGROW>
    end

    data = [data, part.data]; %#ok<AGROW>
end

EEG.data   = data;
EEG.pnts   = size(data, 2);
EEG.trials = 1;
EEG.event  = events;

% The files label channels 'Fc5.', 'Cpz.', 'Fp1.', 'Afz.'. The template
% lookup wants standard 10-10 names: 'FC5', 'CPz', 'Fp1', 'AFz'.
labels = upper(strrep({EEG.chanlocs.labels}, '.', ''));
labels = regexprep(labels, 'Z$', 'z');
labels = regexprep(labels, '^FP', 'Fp');
[EEG.chanlocs.labels] = deal(labels{:});

end
