function out = run_pipeline(cfg)
%RUN_PIPELINE Run the whole pipeline over the recordings in cfg.paths.raw.
%
%   out = run_pipeline(cfg)
%
% For each recording:
%   load -> events -> conditions -> preprocess -> channel QC
%        -> clean and epoch -> subject QC -> connectivity
% and then, across recordings, the configured group contrast.
%
% Per-recording results are written to
%   <derivatives>/subjects/<recordingId>.mat
% the cleaned epochs, when cfg.saveEpochs is true, to
%   <derivatives>/epochs/<recordingId>.mat     (read by LOAD_EPOCH_RECORDS)
% and the group result to
%   <derivatives>/group/<contrastName>.mat
% with a QC summary CSV beside it.
%
% A recording that fails QC is kept in the record, with its reasons, and
% skipped for connectivity. Failure at channel QC also skips cleaning and
% epoching; the exclusion is saved with the metrics available at that stage.
% A recording that is epoched but fails the second QC pass keeps its epoch
% file, marked include = false, so the extensions can report the exclusion.

if nargin < 1 || isempty(cfg)
    error('run_pipeline:noConfig', ...
          'Pass a configuration, for example cfg = config_example(projectDir).');
end

rng(cfg.rngSeed);

subjectDir = fullfile(cfg.paths.derivatives, 'subjects');
groupDir   = fullfile(cfg.paths.derivatives, 'group');
if ~isfolder(subjectDir), mkdir(subjectDir); end
if ~isfolder(groupDir),   mkdir(groupDir);   end

listing = dir(fullfile(cfg.paths.raw, cfg.recording.folderPattern));
listing = listing([listing.isdir]);
listing = listing(~ismember({listing.name}, {'.', '..'}));
if isempty(listing)
    error('run_pipeline:noRecordings', ...
          'No folders matching "%s" in %s.', cfg.recording.folderPattern, cfg.paths.raw);
end
recordingIds = sort({listing.name});

% Stop if the derivatives folder has files from recordings not in this run.
savedFiles = [dir(fullfile(subjectDir, '*.mat')); ...
              dir(fullfile(cfg.paths.derivatives, 'epochs', '*.mat'))];
for k = 1:numel(savedFiles)
    [~, savedId] = fileparts(savedFiles(k).name);
    if ~ismember(savedId, recordingIds)
        error('run_pipeline:staleRecording', ...
              'Derivative %s is outside the current recording selection. Use a fresh derivatives directory.', ...
              savedFiles(k).name);
    end
end
groupFile = fullfile(groupDir, [cfg.contrast.name '.mat']);
qcFile = fullfile(groupDir, 'qc_summary.csv');
if ~cfg.overwrite && (~isempty(savedFiles) || isfile(groupFile) || isfile(qcFile))
    error('run_pipeline:existingOutput', ...
          ['Derivatives already exist. Use a fresh derivatives directory, or set ' ...
           'cfg.overwrite = true to recompute the core and then every required extension.']);
end

% Checks passed. Delete the old group file and QC table now, so a recording
% that fails later can't leave last run's versions behind.
if isfile(groupFile), delete(groupFile); end
if isfile(qcFile), delete(qcFile); end

subjects = struct('id', {}, 'qc', {}, 'conn', {});

for r = 1:numel(recordingIds)
    id = recordingIds{r};
    resultFile = fullfile(subjectDir, [id '.mat']);

    if cfg.verbose
        fprintf('\n== %s ==\n', id);
    end

    result = process_one(cfg, id);

    save(resultFile, 'result');
    subjects(end + 1) = to_subject_entry(result); %#ok<AGROW>
end

qcTable = qc_summary_table(subjects);
writetable(qcTable, qcFile);

% ---- group --------------------------------------------------------------
if cfg.verbose
    fprintf('\n== group ==\n');
end

group = extract_group_contrast(cfg, subjects);
group.config = rmfield(cfg, 'paths');
save(groupFile, 'group');

out.cfg      = cfg;
out.subjects = subjects;
out.group    = group;
out.qcTable  = qcTable;

if cfg.verbose
    fprintf('\nWrote %s\n', fullfile(groupDir, [cfg.contrast.name '.mat']));
end

end

% =========================================================================

function result = process_one(cfg, id)
% One recording, start to finish.

result.id = id;
result.config = rmfield(cfg, 'paths');
result.matlabVersion = version;

rec = load_recording(cfg, id);
[events, eventInfo] = extract_events(cfg, rec);
[trials, trialSummary] = assign_conditions(cfg, rec, events, eventInfo);

[EEG, prep] = preprocess_eeg(cfg, rec, trials);

% First QC pass: channel quality is known now, and a recording that fails
% here would fail later anyway.
metrics.recording          = id;
metrics.badChannelFraction = prep.badChannelFraction;
qc = evaluate_subject_qc(cfg, metrics);

epochInfo = [];
if qc.include
    [EEG, epochInfo] = clean_and_epoch(cfg, EEG, trials);

    % Second QC pass, with everything known.
    metrics.componentFraction = epochInfo.componentFraction;
    metrics.retention         = epochInfo.retention;
    metrics.conditionCounts   = epochInfo.conditionCounts;
    qc = evaluate_subject_qc(cfg, metrics);
elseif cfg.verbose
    fprintf('  cleaning and epoching skipped: recording excluded by channel QC\n');
end

if cfg.saveEpochs
    save_epoch_record(cfg, id, EEG, qc, ~isempty(epochInfo));
else
    % No epochs saved this run: delete any old epoch file so extensions can't
    % read stale data.
    save_epoch_record(cfg, id, EEG, qc, false);
end

if qc.include
    conn = compute_connectivity(cfg, EEG);
else
    conn = [];
    if cfg.verbose
        fprintf('  connectivity skipped: recording excluded by QC\n');
    end
end

result.eventInfo    = eventInfo;
result.trialSummary = trialSummary;
result.trials       = trials;
result.prep         = prep;
result.epochInfo    = epochInfo;
result.qc           = qc;
result.conn         = conn;

end

% -------------------------------------------------------------------------

function save_epoch_record(cfg, id, EEG, qc, epoched)
% Cleaned epochs plus labels and the QC decision, in the record format the
% epoch-based extensions read. Only the fields they use are kept.

epochDir = fullfile(cfg.paths.derivatives, 'epochs');
target   = fullfile(epochDir, [id '.mat']);

if ~epoched
    % Nothing to save; drop a stale file from an earlier run.
    if isfile(target), delete(target); end
    return;
end
if ~isfolder(epochDir), mkdir(epochDir); end

record.id  = id;
record.EEG = struct('data', EEG.data, 'srate', EEG.srate, 'times', EEG.times);
record.EEG.chanlocs = EEG.chanlocs;
record.labels.condition  = EEG.etc.pipeline.epochCondition(:);
record.labels.transition = EEG.etc.pipeline.epochTransition(:);
record.include = qc.include;
record.reason  = strjoin(qc.reasons, '; ');

save(target, 'record', '-v7.3');

end

% -------------------------------------------------------------------------

function entry = to_subject_entry(result)

entry.id   = result.id;
entry.qc   = result.qc;
if isfield(result, 'conn')
    entry.conn = result.conn;
else
    entry.conn = [];
end

end

% -------------------------------------------------------------------------

function qcTable = qc_summary_table(subjects)
% One row per recording: the decision, the reasons and the headline metrics.

n = numel(subjects);
recording = cell(n, 1);
included  = false(n, 1);
reasons   = cell(n, 1);
badChannelFraction = nan(n, 1);
componentFraction  = nan(n, 1);
retention          = nan(n, 1);

for k = 1:n
    recording{k} = subjects(k).id;
    included(k)  = subjects(k).qc.include;
    reasons{k}   = strjoin(subjects(k).qc.reasons, '; ');

    m = subjects(k).qc.metrics;
    if isfield(m, 'badChannelFraction'), badChannelFraction(k) = m.badChannelFraction; end
    if isfield(m, 'componentFraction'),  componentFraction(k)  = m.componentFraction;  end
    if isfield(m, 'retention'),          retention(k)          = m.retention;          end
end

qcTable = table(recording, included, badChannelFraction, componentFraction, ...
                retention, reasons);

end
