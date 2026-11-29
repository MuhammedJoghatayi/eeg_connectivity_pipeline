function out = run_powercorr_mi(cfg, records)
%RUN_POWERCORR_MI Power-envelope correlation and binned MI on cleaned epochs.
%
%   out = run_powercorr_mi(cfg)            % loads <derivatives>/epochs
%   out = run_powercorr_mi(cfg, records)   % explicit records
%
% RECORDS follows the contract of LOAD_EPOCH_RECORDS (.id, .EEG, .labels,
% optional .include/.reason). Settings come from cfg.powercorrMI; bands, the
% per-condition trial minimum and the analysis window are shared with
% cfg.connectivity. Each epoch is filtered whole and then cut to the window.
% Outputs go to <derivatives>/powercorr_mi; existing outputs need
% cfg.overwrite = true.

ccfg = cfg.powercorrMI;
ccfg.bands = cfg.connectivity.bands;
ccfg.minTrialsPerCondition = cfg.connectivity.minTrials;
ccfg.windowSec = cfg.connectivity.windowSec;
ccfg.overwrite = cfg.overwrite;
ccfg.verbose = cfg.verbose;
ccfg.outputDir = fullfile(cfg.paths.derivatives,'powercorr_mi');

target = fullfile(ccfg.outputDir,'powercorr_mi_results.mat');
if isfile(target) && ~ccfg.overwrite
    error('run_powercorr_mi:existingOutput', ...
          ['Output already exists: %s. Use a fresh derivatives directory, or ' ...
           'set cfg.overwrite = true to recompute. Rerun upstream stages first ' ...
           'if inputs or core settings changed.'], target);
end
if nargin < 2 || isempty(records), records = load_epoch_records(cfg); end
if ~isstruct(records) || isempty(records)
    error('run_powercorr_mi:noRecords','records must be a nonempty struct array.');
end

out.config = rmfield(ccfg, 'outputDir');
out.matlabVersion = version;
out.recordings = struct('id',{},'connectivity',{});
summaryRows = {};
skippedRows = {};

for r = 1:numel(records)
    rec = records(r);
    validate_record(rec,r);
    id = char(rec.id);
    include = true;
    reason = '';
    if isfield(rec,'include') && ~isempty(rec.include), include = logical(rec.include); end
    if isfield(rec,'reason') && ~isempty(rec.reason), reason = char(rec.reason); end
    if ~include
        skippedRows(end+1,:) = {id,'upstream_qc',reason}; %#ok<AGROW>
        continue;
    end

    conn = compute_powercorr_mi(rec.EEG,rec.labels,ccfg);
    idx = numel(out.recordings)+1;
    out.recordings(idx).id = id;
    out.recordings(idx).connectivity = conn;

    nSkipped = sum([conn.results.skipped]);
    summaryRows(end+1,:) = {id,size(rec.EEG.data,1),size(rec.EEG.data,3), ...
                            numel(conn.results)-nSkipped,nSkipped}; %#ok<AGROW>
end

out.summary = summary_table(summaryRows);
out.skipped = skipped_table(skippedRows);

if ~isfolder(ccfg.outputDir), mkdir(ccfg.outputDir); end
writetable(out.summary,fullfile(ccfg.outputDir,'powercorr_mi_summary.csv'));
writetable(out.skipped,fullfile(ccfg.outputDir,'powercorr_mi_skipped.csv'));
if height(out.skipped) > 0
    fprintf('powercorr_mi: %d recording(s) skipped; reasons in %s\n', ...
            height(out.skipped), fullfile(ccfg.outputDir, 'powercorr_mi_skipped.csv'));
end
save(target,'out','-v7.3');
if ccfg.verbose
    fprintf('Wrote powercorr_mi extension outputs to %s\n', ccfg.outputDir);
end
end

function validate_record(rec,idx)
for f={'id','EEG','labels'}
    if ~isfield(rec,f{1})
        error('run_powercorr_mi:badRecord','records(%d) missing %s.',idx,f{1});
    end
end
end

function T=summary_table(rows)
names={'recording','nChannels','nEpochs','nConditionsComputed','nConditionsSkipped'};
if isempty(rows), T=cell2table(cell(0,numel(names)),'VariableNames',names);
else, T=cell2table(rows,'VariableNames',names); end
end

function T=skipped_table(rows)
names={'recording','stage','reason'};
if isempty(rows), T=cell2table(cell(0,numel(names)),'VariableNames',names);
else, T=cell2table(rows,'VariableNames',names); end
end
