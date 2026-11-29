function [EEG, prep] = preprocess_eeg(cfg, rec, trials)
%PREPROCESS_EEG Continuous preprocessing in EEGLAB, up to and including ICA.
%
%   [EEG, prep] = preprocess_eeg(cfg, rec, trials)
%
% Steps, in order:
%   1. import the concatenated recording and attach channel locations
%   2. insert boundary events at the part junctions and the trial events
%   3. resample, rebuilding event latencies from their stored times
%   4. high-pass (and optionally low-pass) the analysis copy
%   5. notch the line frequency
%   6. detect bad channels with clean_rawdata, channel criteria only
%   7. train ICA (Picard) on a separate, more strongly high-passed copy
%   8. transfer the decomposition to the analysis copy and run ICLabel
%
% Returns the continuous EEG with its ICA decomposition and ICLabel
% classes, plus a prep struct of QC metrics. Components are removed later,
% in clean_and_epoch, so its thresholds can change without rerunning ICA.
%
% Two choices to know about:
%
% * ASR (clean_rawdata's burst and window criteria) is off. clean_rawdata
%   only flags bad channels here; repairing the continuous data first
%   would change what ICA learns from.
%
% * ICA is trained on a ~1 Hz high-passed copy and the weights are applied
%   to the 0.5 Hz analysis copy. The higher cutoff gives a cleaner
%   decomposition, but connectivity needs the low frequencies it removes.

require_function('pop_importdata',  'EEGLAB');
require_function('pop_resample',    'EEGLAB');
require_function('pop_eegfiltnew',  'EEGLAB');
require_function('eeg_checkset',    'EEGLAB');
require_function('iclabel',         'the ICLabel plugin');

if exist('clean_artifacts', 'file') ~= 2 && exist('clean_rawdata', 'file') ~= 2
    error('preprocess_eeg:missingDependency', ...
          ['Bad-channel detection needs the clean_rawdata plugin (function ' ...
           'clean_artifacts or clean_rawdata). Install it in EEGLAB.']);
end
if strcmpi(cfg.ica.method, 'picard') && exist('picard', 'file') ~= 2
    error('preprocess_eeg:missingDependency', ...
          ['cfg.ica.method is ''picard'' but the Picard plugin was not found. ' ...
           'Install it, or set cfg.ica.method to another method that pop_runica ' ...
           'supports. The pipeline will not silently switch method.']);
end

% ---- 1. import ----------------------------------------------------------
EEG = pop_importdata('dataformat', 'array', 'data', rec.data, ...
                     'srate', rec.srate, 'nbchan', size(rec.data, 1), ...
                     'setname', sprintf('%s_continuous', rec.id));

for c = 1:numel(rec.channelLabels)
    EEG.chanlocs(c).labels = rec.channelLabels{c};
end
EEG = attach_channel_locations(cfg, EEG);

% ---- 2. events ----------------------------------------------------------
for b = 1:numel(rec.partBoundaries)
    EEG.event(end + 1).type     = 'boundary';
    EEG.event(end).latency      = rec.partBoundaries(b) - 0.5;
    EEG.event(end).duration     = 0;
end

usable = trials.valid & ~cellfun(@isempty, trials.condition);
trialRows = find(usable);
for k = 1:numel(trialRows)
    t = trialRows(k);
    EEG.event(end + 1).type = trials.condition{t};
    EEG.event(end).latency  = trials.sample(t);
    EEG.event(end).duration = 0;
    EEG.event(end).condition           = trials.condition{t};
    EEG.event(end).transitioncondition = trials.transitionCondition{t};
    EEG.event(end).phase     = trials.phase{t};
    EEG.event(end).blocklabel = trials.block{t};
    EEG.event(end).task      = trials.task{t};
    EEG.event(end).timesec   = trials.timeSec(t);
end
EEG = eeg_checkset(EEG, 'eventconsistency');

% ---- 3. resample --------------------------------------------------------
if ~isempty(cfg.recording.resampleTo) && cfg.recording.resampleTo < EEG.srate
    EEG = pop_resample(EEG, cfg.recording.resampleTo);
    % Rebuild latencies from the stored times; rescaling them again and again
    % piles up rounding error over a long recording.
    for e = 1:numel(EEG.event)
        if isfield(EEG.event, 'timesec') && ~isempty(EEG.event(e).timesec)
            EEG.event(e).latency = EEG.event(e).timesec * EEG.srate + 1;
        end
    end
    EEG = eeg_checkset(EEG, 'eventconsistency');
end

% ---- 4-5. filtering -----------------------------------------------------
if ~isempty(cfg.filter.highpassHz) && cfg.filter.highpassHz > 0
    EEG = pop_eegfiltnew(EEG, 'locutoff', cfg.filter.highpassHz);
end
if ~isempty(cfg.filter.lowpassHz) && cfg.filter.lowpassHz > 0
    EEG = pop_eegfiltnew(EEG, 'hicutoff', cfg.filter.lowpassHz);
end
if ~isempty(cfg.filter.lineFreqHz) && cfg.filter.lineFreqHz > 0 ...
        && cfg.filter.lineFreqHz < EEG.srate / 2
    half = cfg.filter.lineWidthHz / 2;
    EEG = pop_eegfiltnew(EEG, 'locutoff', cfg.filter.lineFreqHz - half, ...
                              'hicutoff', cfg.filter.lineFreqHz + half, ...
                              'revfilt', 1);
end
EEG = eeg_checkset(EEG);

% ---- 6. bad channels ----------------------------------------------------
originalChanlocs = EEG.chanlocs;
nBefore = EEG.nbchan;

if exist('clean_artifacts', 'file') == 2
    cleaned = clean_artifacts(EEG, ...
        'FlatlineCriterion',  cfg.channels.flatlineSec, ...
        'ChannelCriterion',   cfg.channels.correlation, ...
        'LineNoiseCriterion', cfg.channels.lineNoiseSD, ...
        'Highpass',           'off', ...
        'BurstCriterion',     'off', ...
        'WindowCriterion',    'off');
else
    % Older plugin versions expose the positional interface only.
    cleaned = clean_rawdata(EEG, cfg.channels.flatlineSec, -1, ...
                            cfg.channels.correlation, cfg.channels.lineNoiseSD, -1, -1);
end

badChannels = setdiff({originalChanlocs.labels}, {cleaned.chanlocs.labels});
EEG = cleaned;
EEG.etc.pipeline.badChannels      = badChannels;
EEG.etc.pipeline.originalChanlocs = originalChanlocs;

if EEG.nbchan < 3
    error('preprocess_eeg:tooFewChannels', ...
          '%s has only %d channels left after bad-channel detection.', rec.id, EEG.nbchan);
end

% ---- 7. ICA -------------------------------------------------------------
forICA = EEG;
if ~isempty(cfg.filter.icaHighpassHz) && cfg.filter.icaHighpassHz > cfg.filter.highpassHz
    forICA = pop_eegfiltnew(forICA, 'locutoff', cfg.filter.icaHighpassHz);
end

icaTimer = tic;
forICA = pop_runica(forICA, 'icatype', cfg.ica.method, ...
                    'maxiter', cfg.ica.maxIterations);
icaSeconds = toc(icaTimer);

EEG.icaweights  = forICA.icaweights;
EEG.icasphere   = forICA.icasphere;
EEG.icachansind = forICA.icachansind;
EEG = eeg_checkset(EEG, 'ica');

% ---- 8. ICLabel ---------------------------------------------------------
EEG = iclabel(EEG);
EEG.setname = sprintf('%s_preprocessed', rec.id);

% ---- QC metrics ---------------------------------------------------------
prep.recording           = rec.id;
prep.srate               = EEG.srate;
prep.nChannelsBefore     = nBefore;
prep.nChannelsAfter      = EEG.nbchan;
prep.badChannels         = badChannels;
prep.badChannelFraction  = numel(badChannels) / nBefore;
prep.icaMethod           = cfg.ica.method;
prep.nComponents         = size(EEG.icaweights, 1);
prep.icaSeconds          = icaSeconds;
prep.nTrialEventsInserted = numel(trialRows);

if cfg.verbose
    fprintf('  preprocessed: %d/%d channels kept, %d bad (%.1f%%), %d ICs by %s in %.1f min\n', ...
            prep.nChannelsAfter, prep.nChannelsBefore, numel(badChannels), ...
            100 * prep.badChannelFraction, prep.nComponents, prep.icaMethod, ...
            icaSeconds / 60);
end

end

% =========================================================================

function EEG = attach_channel_locations(cfg, EEG)
% Use the montage file if one is configured, otherwise look the labels up in
% EEGLAB's standard template (which works for 10-20 / 10-10 style labels).

if ~isempty(cfg.paths.channelLocations)
    if exist(cfg.paths.channelLocations, 'file') ~= 2
        error('preprocess_eeg:missingMontage', ...
              'cfg.paths.channelLocations points at a file that does not exist: %s', ...
              cfg.paths.channelLocations);
    end
    EEG = pop_chanedit(EEG, 'load', {cfg.paths.channelLocations, 'filetype', 'autodetect'});
    return;
end

template = locate_standard_template();
EEG = pop_chanedit(EEG, 'lookup', template);

if ~isfield(EEG.chanlocs, 'X')
    error('preprocess_eeg:unlocatedChannels', ...
          ['The channel-location lookup produced no coordinates at all. Check ' ...
           'that the channel labels follow 10-20 conventions, or set ' ...
           'cfg.paths.channelLocations to your montage file.']);
end

located = arrayfun(@(c) ~isempty(c.X), EEG.chanlocs);
if ~all(located)
    missing = {EEG.chanlocs(~located).labels};
    error('preprocess_eeg:unlocatedChannels', ...
          ['No coordinates were found for %d channel(s): %s. Supply a montage ' ...
           'file in cfg.paths.channelLocations. Interpolation and ICLabel both ' ...
           'need channel positions.'], numel(missing), strjoin(missing, ', '));
end

end

% -------------------------------------------------------------------------

function template = locate_standard_template()
% Find EEGLAB's standard electrode template.

dipfitPath = which('dipfit');
if isempty(dipfitPath)
    dipfitPath = which('pop_dipfit_settings');
end
if isempty(dipfitPath)
    error('preprocess_eeg:noTemplate', ...
          ['Channel locations are needed. Either set ' ...
           'cfg.paths.channelLocations, or install the EEGLAB dipfit plugin ' ...
           'so that the standard template can be used for label lookup.']);
end

candidates = { ...
    fullfile(fileparts(dipfitPath), 'standard_BESA', 'standard-10-5-cap385.elp'), ...
    fullfile(fileparts(dipfitPath), 'standard_BEM',  'elec', 'standard_1005.elc')};

for k = 1:numel(candidates)
    if exist(candidates{k}, 'file') == 2
        template = candidates{k};
        return;
    end
end

error('preprocess_eeg:noTemplate', ...
      ['Could not find a standard electrode template next to dipfit (%s). ' ...
       'Set cfg.paths.channelLocations to your montage file.'], fileparts(dipfitPath));

end

% -------------------------------------------------------------------------

function require_function(name, owner)

if exist(name, 'file') ~= 2 && exist(name, 'builtin') ~= 5
    error('preprocess_eeg:missingDependency', ...
          '%s is required (function "%s") but was not found on the MATLAB path.', ...
          owner, name);
end

end
