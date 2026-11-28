function cfg = config_example(projectDir)
%CONFIG_EXAMPLE Configuration for the EEG connectivity pipeline.
%
%   cfg = config_example()
%   cfg = config_example(projectDir)
%
% Copy this file, rename it and edit the values for your dataset. Every
% setting the pipeline and its extensions read is here.
%
% Core sections come first. The extension sections at the end hold only
% what's specific to each extension; bands, measures, minimum trials, seed,
% overwrite/verbose and output folders are set once in the core sections
% and shared.
%
% These defaults make the synthetic demo run. Check them against your montage,
% paradigm and amplifier before using real data.

if nargin < 1 || isempty(projectDir)
    projectDir = fullfile(pwd, 'project');
end

%% Paths ------------------------------------------------------------------
cfg.paths.raw          = fullfile(projectDir, 'raw');
cfg.paths.derivatives  = fullfile(projectDir, 'derivatives');

% Toolbox locations. Leave empty if toolboxes already on the MATLAB path;
% setup(cfg) adds the rest and reports what it found.
cfg.paths.eeglab    = '';
cfg.paths.fieldtrip = '';
cfg.paths.bct       = '';   % Brain Connectivity Toolbox, graph extension only

% Channel locations. Either a montage file (supported formats: *.ced, *.elp, *.sfp, *.locs) or ''
% to look the labels up in EEGLAB's standard template, which works when the
% channel labels follow the 10-20 / 10-10 conventions. The lookup requires
% the DIPFIT plugin and its standard electrode template; setup.m checks both.
cfg.paths.channelLocations = '';

%% Recording layout -------------------------------------------------------
% One folder per recording under cfg.paths.raw; one or more part files per
% folder (see docs/pipeline.md). eeglab_to_parts writes this layout from an
% EEGLAB dataset.
cfg.recording.folderPattern = 'rec*';
cfg.recording.partPattern   = '_part';      % files are <id><partPattern><n>.mat

cfg.recording.expectedSrate = 500;          % [] to accept whatever the file says
cfg.recording.resampleTo    = 250;          % [] for no resampling

% Row indices in the stored array; they depend on your acquisition setup.
cfg.recording.dataChannels    = 1:32;
cfg.recording.excludeChannels = [];         % e.g. mastoid/reference rows
cfg.recording.triggerChannel  = 33;

%% Trigger encodings ------------------------------------------------------
% Codes are whatever your stimulus program sends. Declare one encoding per
% variant if the trigger scheme changed during data collection; appliesTo
% lists the recording ids it covers, or {'default'} for the rest.
%
% The codes below are invented for the synthetic demo.
cfg.events.refractoryMs      = 5;    % pulses closer than this are one event
cfg.events.decodeWindowMs    = 8;    % window after onset read for the code
cfg.events.minIntervalMs     = 200;  % QC flag only
cfg.events.duplicateMarkerMs = 100;  % markers repeated within this collapse

enc = struct();
enc.name        = 'demo';
enc.appliesTo   = {'default'};
enc.trialOnset  = struct('code', {11, 12}, 'task', {'Task1', 'Task2'});
enc.trialOffset = [21 22];
enc.blockStart  = struct('code', {31, 32, 33}, ...
                         'block',        {'Task1', 'Task2', 'Mixed'}, ...
                         'expectedTask', {'Task1', 'Task2', ''});
enc.pause       = 41;
cfg.events.encodings = enc;

%% Design -----------------------------------------------------------------
cfg.design.phaseLabels = {'Pre', 'Post'};   % before and after the exposure

% How the exposure boundary is located.
%   'gap'    the longest pause -> block-start interval; it must last at
%            least minGapSec, or the run stops.
%   'marker' the first event labeled markerLabel
%   'sample' an explicit sample index, the same for every recording
cfg.design.exposure.mode        = 'gap';
cfg.design.exposure.minGapSec   = 30;
cfg.design.exposure.markerLabel = '';
cfg.design.exposure.sample      = [];

cfg.design.blockLabels     = {'Task1', 'Task2', 'Mixed'};

% Condition labels are built with sprintf. No code checks for specific
% label text, so any naming scheme works.
cfg.design.conditionFormat = '%s_Exposure_%s';        % phase, block

cfg.design.transition.enabled         = true;
cfg.design.transition.blocks          = {'Mixed'};
cfg.design.transition.switchLabel     = 'Switch';
cfg.design.transition.repeatLabel     = 'NonSwitch';
cfg.design.transition.maxGapSec       = 5;            % predecessor validity
cfg.design.transition.conditionFormat = '%s_Exposure_%s';  % phase, transition

%% Filtering --------------------------------------------------------------
cfg.filter.highpassHz    = 0.5;   % analysis copy
cfg.filter.lowpassHz     = [];    % [] to skip
cfg.filter.icaHighpassHz = 1.0;   % higher-passed copy used to train ICA
cfg.filter.lineFreqHz    = 50;    % [] to skip the notch
cfg.filter.lineWidthHz   = 4;     % total width of the notch

%% Bad channels (clean_rawdata, channel criteria only) --------------------
cfg.channels.flatlineSec = 5;
cfg.channels.correlation = 0.8;
cfg.channels.lineNoiseSD = 4;

%% ICA --------------------------------------------------------------------
cfg.ica.method        = 'picard';
cfg.ica.maxIterations = 500;

%% Component classification (ICLabel) -------------------------------------
cfg.iclabel.classes    = {'Muscle', 'Eye', 'Heart', 'Line Noise', 'Channel Noise'};
cfg.iclabel.thresholds = [0.80, 0.80, 0.80, 0.80, 0.80];

%% Epoching and artifact rejection ---------------------------------------
cfg.epoch.windowSec   = [-0.5 1.5];   % relative to trial onset
cfg.epoch.baselineSec = [];           % seconds; [] = no baseline subtraction
cfg.epoch.amplitudeUv = [-500 500];
cfg.epoch.jointProbSD = 5;
cfg.epoch.kurtosisSD  = 5;

%% Subject-level quality control -----------------------------------------
% Criterion-based inclusion. A recording that fails any gate is reported
% with its reason and left out of the group contrast.
cfg.qc.maxBadChannelFraction        = 0.15;
cfg.qc.minEpochRetention            = 0.70;   % of candidate epochs
cfg.qc.minTrialsPerCondition        = 15;     % for the contrast conditions
cfg.qc.maxComponentRejectionFraction = 0.40;

%% Connectivity -----------------------------------------------------------
% The bands, measures and minimum epoch count below are shared: sensor
% connectivity, template source connectivity and PowerCorr/MI all use them,
% so sensor and source results stay aligned band for band.
cfg.connectivity.windowSec = [0 1];   % inside the epoch
cfg.connectivity.bands = struct( ...
    'name',  {'theta', 'alpha', 'beta', 'gamma'}, ...
    'range', {[4 8],   [8 13],  [13 30], [30 45]});

% 'dwpli' uses FieldTrip's debiased estimator of squared wPLI (no square root).
% dWPLI is the primary measure; PLV and coherence are complementary.
cfg.connectivity.measures  = {'dwpli', 'plv', 'coh'};
cfg.connectivity.minTrials = 12;      % epochs per condition, all extensions too

%% Group contrast ---------------------------------------------------------
cfg.contrast.name  = 'SwitchTrials';
cfg.contrast.condA = 'Pre_Exposure_Switch';
cfg.contrast.condB = 'Post_Exposure_Switch';

%% Run control ------------------------------------------------------------
cfg.rngSeed    = 42;
cfg.verbose    = true;
cfg.overwrite  = false;  % stop if outputs exist; true for recomputation
cfg.saveEpochs = true;   % keep cleaned epochs for the epoch-based extensions

%% =========================================================================
%% Extensions (optional; each runs on run_pipeline outputs)
%% =========================================================================

%% Graph metrics: extensions/graph, needs BCT ------------------------------
% Empty conditions means every non-skipped condition in the core output.
cfg.graph.conditions = {};

% Connectivity matrices used as graph weights. dWPLI by default; think
% twice before adding 'plv' or 'coh': they keep zero-lag coupling and pick
% up more volume conduction.
cfg.graph.measures = {'dwpli'};

% Target densities for proportional thresholding. The achieved density is
% saved for every graph, because zero or tied weights can make it differ.
cfg.graph.densities = [0.10 0.15 0.20 0.25 0.30];

% Debiased dWPLI can be slightly negative around zero; those estimates are not
% negative connections, so they are truncated to zero and their fraction is
% logged. Negative PLV/coherence is an input error, not repaired.
cfg.graph.dwpliNegativePolicy = 'zero';   % 'zero' or 'error'
cfg.graph.otherNegativePolicy = 'error';
cfg.graph.symmetryTolerance   = 1e-10;

% Louvain is stochastic: repeat and keep the partition with maximum Q.
cfg.graph.modularityRepeats = 20;

% Small-world sigma is off by default: random nulls for every recording x
% condition x band x density take most of the run time. Turn it on if your
% analysis plan names the cells to test.
cfg.graph.smallWorld.enabled          = false;
cfg.graph.smallWorld.nRandom          = 100;
cfg.graph.smallWorld.rewireIterations = 5;

%% Group inference and NBS: extensions/stats -------------------------------
% A contrast is a within-recording linear combination of conditions whose
% coefficients sum to zero.
c1.name         = 'PrePost_Switch';
c1.conditions   = {'Pre_Exposure_Switch', 'Post_Exposure_Switch'};
c1.coefficients = [-1 1];
c1.description  = 'Post minus Pre during Switch trials';

c2.name         = 'Exposure_x_Switch';
c2.conditions   = {'Pre_Exposure_Switch', 'Post_Exposure_Switch', ...
                   'Pre_Exposure_NonSwitch', 'Post_Exposure_NonSwitch'};
c2.coefficients = [-1 1 1 -1];
c2.description  = '(Post-Pre) Switch minus (Post-Pre) NonSwitch';
cfg.stats.contrasts = [c1 c2];

% Graph endpoints are the density-normalized AUC summaries from the graph
% extension. Small-worldness stays out while its null normalization is off.
cfg.stats.graph.enabled = true;
cfg.stats.graph.measure = 'dwpli';
cfg.stats.graph.metrics = { ...
    'meanClustering_aucDensity', ...
    'globalEfficiency_aucDensity', ...
    'characteristicPathLength_aucDensity', ...
    'modularityQ_aucDensity'};
cfg.stats.graph.bands         = {};      % empty = every band in the graph output
cfg.stats.graph.nPermutations = 5000;
cfg.stats.graph.minSubjects   = 10;
cfg.stats.graph.fdrQ          = 0.05;
cfg.stats.graph.fdrScope      = 'all';   % 'all' endpoints x bands x contrasts, or 'contrast'

% NBS on unthresholded connectivity. Each permutation takes the largest
% component across requested bands and both signs, so p-values are
% FWE-corrected across edges and bands within a contrast; a Bonferroni factor
% across contrasts is applied on top.
cfg.stats.nbs.enabled                = true;
cfg.stats.nbs.measure                = 'dwpli';
cfg.stats.nbs.bands                  = {};   % empty = every core band
cfg.stats.nbs.primaryThresholdT      = 3.1;
cfg.stats.nbs.nPermutations          = 5000;
cfg.stats.nbs.alpha                  = 0.05;
cfg.stats.nbs.minSubjects            = 10;
cfg.stats.nbs.tail                   = 'two-sided';
cfg.stats.nbs.componentStatistic     = 'extent';   % or 'intensity' = sum(abs(t))
cfg.stats.nbs.correctAcrossBands     = true;
cfg.stats.nbs.correctAcrossContrasts = true;

%% Vigilance confound check: extensions/vigilance -------------------------
% Spectral state proxies, not a drowsiness diagnosis. Without a
% counterbalanced order they can't separate an exposure effect from
% time-on-task.
cfg.vigilance.windowSec = [];   % [] = the whole epoch (a state measure, not an
                                % event-related one); or [start end] seconds

% A relative-power partition of 1-30 Hz, not a set of connectivity bands.
% Band names shared with cfg.connectivity.bands must keep the same edges;
% the runner checks this. Edges are [low, high), with beta's upper edge kept.
cfg.vigilance.bands.delta = [1 4];
cfg.vigilance.bands.theta = [4 8];
cfg.vigilance.bands.alpha = [8 13];
cfg.vigilance.bands.beta  = [13 30];

% Absent labels are ignored; a region with fewer than minRegionalChannels
% present reports NaN for its markers.
cfg.vigilance.frontalChannels     = {'Fz', 'F3', 'F4', 'F1', 'F2', 'FCz'};
cfg.vigilance.posteriorChannels   = {'O1', 'O2', 'Oz', 'POz', 'PO7', 'PO8'};
cfg.vigilance.minRegionalChannels = 2;

% A label may be a base condition or a transition label.
cfg.vigilance.contrasts = struct( ...
    'name', {'Switch', 'NonSwitch'}, ...
    'pre',  {'Pre_Exposure_Switch', 'Pre_Exposure_NonSwitch'}, ...
    'post', {'Post_Exposure_Switch', 'Post_Exposure_NonSwitch'});
cfg.vigilance.aggregation   = 'mean';   % across epochs: 'mean' or 'median'
cfg.vigilance.nPermutations = 5000;
cfg.vigilance.fdrAlpha      = 0.05;

%% Template source connectivity: extensions/source ------------------------
% Exploratory: FieldTrip's standard BEM, standard 10-5 electrodes, an MNI
% grid and atlas ROIs, for data without individual MRIs or digitized
% electrodes. Less anatomically precise than subject-specific reconstruction.
% The spatial filter is fitted on the whole epoch; connectivity uses
% cfg.connectivity.windowSec, as in the sensor analysis.

% EEG forward models assume a common average reference, applied after the
% channels are matched to the template. Enough of the montage must match.
cfg.source.enforceAverageReference = true;
cfg.source.minMatchedChannels      = 16;
cfg.source.minMatchedFraction      = 0.80;

% FieldTrip template files (resolved inside the FieldTrip installation).
cfg.source.electrodeTemplate   = 'standard_1005.elc';
cfg.source.headmodelTemplate   = 'standard_bem.mat';
cfg.source.sourcemodelTemplate = 'standard_sourcemodel3d8mm.mat';
cfg.source.atlasTemplate       = fullfile('aal', 'ROI_MNI_V4.nii');

% Example ROI panel from the AAL atlas; choose the panel for your task.
roiNames = {'MidFrontal_L', 'MidFrontal_R', 'InfFrontalOper_L', 'InfFrontalOper_R', ...
            'AnteriorCingulate_L', 'AnteriorCingulate_R', 'SMA_L', 'SMA_R', ...
            'SuperiorParietal_L', 'SuperiorParietal_R', 'Insula_L', 'Insula_R'};
atlasMembers = {{'Frontal_Mid_L'}, {'Frontal_Mid_R'}, ...
                {'Frontal_Inf_Oper_L'}, {'Frontal_Inf_Oper_R'}, ...
                {'Cingulum_Ant_L'}, {'Cingulum_Ant_R'}, ...
                {'Supp_Motor_Area_L'}, {'Supp_Motor_Area_R'}, ...
                {'Parietal_Sup_L'}, {'Parietal_Sup_R'}, ...
                {'Insula_L'}, {'Insula_R'}};
cfg.source.rois = struct('name', roiNames, 'members', atlasMembers);
cfg.source.minSourcesPerROI = 1;

% One common LCMV filter per recording, estimated from all retained epochs
% and applied to every condition, so the spatial filter cannot itself create
% a condition difference. ROI time series are the first principal component
% across the ROI's grid points, with one weight vector per recording.
cfg.source.leadfieldNormalize   = 'yes';
cfg.source.lcmv.lambda          = '5%';
cfg.source.lcmv.fixedori        = true;
cfg.source.conditions           = {};   % empty = every label in the epochs

%% PowerCorr and mutual information: extensions/powercorr_mi --------------
% Secondary sensor measures. Both keep zero-lag dependence.
% Each whole epoch is band-pass filtered on its own; the Hilbert amplitude
% becomes log power; samples inside cfg.connectivity.windowSec and away from
% the epoch edges are pooled across epochs before the Pearson correlation.
cfg.powercorrMI.powercorr.enabled     = true;
cfg.powercorrMI.powercorr.transform   = 'logpower';
cfg.powercorrMI.powercorr.edgeTrimSec = 0.05;

% MI on band-limited samples with approximately equiprobable bins and a
% Miller-Madow correction. An effect size, not a null test.
cfg.powercorrMI.mi.enabled          = true;
cfg.powercorrMI.mi.nBins            = 10;
cfg.powercorrMI.mi.biasCorrection   = 'miller-madow';
cfg.powercorrMI.mi.clampNonnegative = true;
cfg.powercorrMI.mi.edgeTrimSec      = 0.05;

end
