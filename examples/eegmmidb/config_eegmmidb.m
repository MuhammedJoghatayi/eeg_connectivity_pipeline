function cfg = config_eegmmidb(projectDir)
%CONFIG_EEGMMIDB Settings for the EEGMMIDB eyes-open / eyes-closed study.
%
%   cfg = config_eegmmidb(projectDir)
%
% Starts from config_example and changes only what describes the dataset:
% its layout, its events and the names of its conditions. Every filter,
% artifact, QC and inference threshold is left at its default; see PLAN.md.

cfg = config_example(projectDir);

%% What the recordings look like
cfg.recording.folderPattern  = 'S*';
cfg.recording.expectedSrate  = 160;
cfg.recording.resampleTo     = [];
cfg.recording.dataChannels   = 1:64;
cfg.recording.triggerChannel = 65;     % eeglab_to_parts puts it after the EEG
cfg.filter.lineFreqHz        = 60;     % recorded in the US

%% Events written by eegmmidb_to_eeglab
enc = struct();
enc.name        = 'eegmmidb_rest';
enc.appliesTo   = {'default'};
enc.trialOnset  = struct('code', 11, 'task', 'Rest');
enc.trialOffset = [];
enc.blockStart  = struct('code', 31, 'block', 'Rest', 'expectedTask', 'Rest');
enc.pause       = [];
cfg.events.encodings = enc;

%% Design: run 1 is the first phase, run 2 the second
cfg.design.phaseLabels          = {'EyesOpen', 'EyesClosed'};
cfg.design.exposure.mode        = 'marker';
cfg.design.exposure.markerLabel = 'code_99';   % first sample of run 2
cfg.design.blockLabels          = {'Rest'};
cfg.design.conditionFormat      = '%s_%s';     % phase, block
cfg.design.transition.enabled   = false;

%% The same contrast, named in the three places that use it
cfg.contrast.name  = 'EyesClosedVsOpen';
cfg.contrast.condA = 'EyesOpen_Rest';
cfg.contrast.condB = 'EyesClosed_Rest';

contrast = struct();
contrast.name         = 'EyesClosed_minus_EyesOpen';
contrast.conditions   = {'EyesOpen_Rest', 'EyesClosed_Rest'};
contrast.coefficients = [-1 1];
contrast.description  = 'Eyes closed minus eyes open, resting';
cfg.stats.contrasts = contrast;

% In the vigilance outputs "pre" is eyes open and "post" is eyes closed.
cfg.vigilance.contrasts = struct('name', 'Rest', ...
                                 'pre',  'EyesOpen_Rest', ...
                                 'post', 'EyesClosed_Rest');

end
