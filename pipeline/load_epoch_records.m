function records = load_epoch_records(cfg)
%LOAD_EPOCH_RECORDS Read the cleaned epochs saved by run_pipeline.
%
%   records = load_epoch_records(cfg)
%
% Reads <cfg.paths.derivatives>/epochs/*.mat, written by RUN_PIPELINE when
% cfg.saveEpochs is true, and returns one record per recording, sorted by id:
%
%   .id       recording identifier
%   .EEG      epoched data: .data (channels x samples x epochs), .srate,
%             .times (ms), .chanlocs (with .labels)
%   .labels   .condition and .transition, one entry per epoch
%   .include  subject QC decision
%   .reason   QC reasons when excluded, '' otherwise
%
% This is the input contract of the epoch-based extensions (vigilance,
% source, powercorr_mi). Recordings that failed channel QC were never
% epoched and have no file.

epochDir = fullfile(cfg.paths.derivatives, 'epochs');
listing = dir(fullfile(epochDir, '*.mat'));
if isempty(listing)
    error('load_epoch_records:noEpochs', ...
          ['No saved epochs in %s. Run run_pipeline(cfg) with ' ...
           'cfg.saveEpochs = true first.'], epochDir);
end
names = sort({listing.name});

records = struct('id', {}, 'EEG', {}, 'labels', {}, 'include', {}, 'reason', {});
for k = 1:numel(names)
    file = fullfile(epochDir, names{k});
    loaded = load(file, 'record');
    if ~isfield(loaded, 'record')
        error('load_epoch_records:badFile', 'No "record" variable in %s.', file);
    end
    rec = loaded.record;
    for f = {'id', 'EEG', 'labels'}
        if ~isfield(rec, f{1})
            error('load_epoch_records:badFile', 'record.%s is missing in %s.', f{1}, file);
        end
    end
    records(k).id      = rec.id;
    records(k).EEG     = rec.EEG;
    records(k).labels  = rec.labels;
    records(k).include = true;
    records(k).reason  = '';
    if isfield(rec, 'include') && ~isempty(rec.include)
        records(k).include = logical(rec.include);
    end
    if isfield(rec, 'reason') && ~isempty(rec.reason)
        records(k).reason = char(rec.reason);
    end
end

end
