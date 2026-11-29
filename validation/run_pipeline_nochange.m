function out = run_pipeline_nochange(workDir)
%RUN_PIPELINE_NOCHANGE The full pipeline on data with no programmed change.
%   control = run_pipeline_nochange();          % <repo>/derivatives/pipeline_nochange
%   control = run_pipeline_nochange(workDir);   % new or empty folder
%
% Generates the standard five synthetic recordings with equal shared alpha
% amplitude before and after (seed 61007001), runs run_pipeline and the
% graph runner at all configured densities, and reports QC, retained trial
% counts, paired alpha estimates and density-specific graph metrics. It
% doesn't test for a direction, significance or a near-zero difference.
% Needs the full EEG stack and BCT. Summary tables go to <workDir>/summary.

repoRoot = fileparts(fileparts(mfilename('fullpath')));
if nargin < 1 || isempty(workDir)
    workDir = fullfile(repoRoot, 'derivatives', 'pipeline_nochange');
end
addpath(repoRoot);
previous = rng; restore = onCleanup(@() rng(previous)); %#ok<NASGU>
fresh_directory(workDir);
bundleDir = fullfile(workDir, 'summary');
mkdir(bundleDir);
out.protocol.dataset = struct('seed',61007001,'couplingPre',0.30,'couplingPost',0.30);
out.protocol.primaryBand = 'alpha';
out.protocol.graphEndpoints = {'meanClustering','globalEfficiency', ...
    'characteristicPathLength','modularityQ'};
out.metadata.localRunTime = datestr(now,30);
out.metadata.matlab = version;
out.metadata.status = 'started';
out.metadata.stage = 'dependencies';
out.metadata.elapsedSeconds = 0;
started = tic;
try
    cfg = config_example(workDir);
    cfg.graph.conditions = {cfg.contrast.condA,cfg.contrast.condB};
    % Keep all other preprocessing, estimator and graph defaults unchanged.
    status = setup(cfg);
    needs = [status.required] | strcmp({status.name},'Brain Connectivity Toolbox');
    missing = {status(needs & ~[status.found]).name};
    assert(isempty(missing),'run_pipeline_nochange:missingDependencies', ...
        'Install the full EEG stack and BCT before running: %s',strjoin(missing,', '));
    % Check BCT now, before spending time on generation and ICA.
    probeOptions = struct('modularityRepeats',1,'smallWorld',struct('enabled',false));
    compute_graph_metrics_bct([0 .9 .6; .9 0 .4; .6 .4 0],0.30,probeOptions);
    checkpoint(out,bundleDir);

    fprintf('\n== fixed no-change synthetic dataset ==\n');
    out.metadata.stage = 'generation';
    checkpoint(out,bundleDir);
    rng(out.protocol.dataset.seed,'twister');
    out.dataset = generate_synthetic_dataset(cfg.paths.raw,out.protocol.dataset);
    cfg.recording.dataChannels = 1:out.dataset.nChannels;
    cfg.recording.triggerChannel = out.dataset.triggerChannel;
    cfg.recording.expectedSrate = out.dataset.srate;
    out.metadata.stage = 'pipeline';
    checkpoint(out,bundleDir);
    out.core = rmfield(run_pipeline(cfg), 'cfg'); % run_demo requires a positive effect; this does not.
    writetable(out.core.qcTable,fullfile(bundleDir,'qc_summary.csv'));
    writetable(out.core.group.excluded,fullfile(bundleDir,'contrast_exclusions.csv'));
    out.paired = paired_estimates(out.core.group,out.dataset);
    writetable(out.paired,fullfile(bundleDir,'paired_alpha.csv'));
    out.metadata.nPairedRecordings = numel(out.core.group.subjects);
    out.metadata.stage = 'graph';
    out.metadata.elapsedSeconds = toc(started);
    checkpoint(out,bundleDir); % retain the core even if a graph dependency fails

    fprintf('\n== graph densities on saved connectivity ==\n');
    out.graph = run_graph_analysis(cfg);
    fields = {'thresholdedGlobal','densityAUC','skipped'};
    files = {'graph_thresholded_global.csv','graph_density_auc.csv','graph_skipped.csv'};
    for k = 1:numel(fields)
        T = out.graph.(fields{k});
        if width(T) > 0, writetable(T,fullfile(bundleDir,files{k})); end
    end
    out.metadata.status = 'complete';
    out.metadata.stage = 'complete';
    out.metadata.elapsedSeconds = toc(started);
    checkpoint(out,bundleDir);
    fprintf('\nCompleted with %d paired recordings. Inspect QC and every outcome.\n', ...
        out.metadata.nPairedRecordings);
    fprintf('No zero-effect or direction assertion was applied. Summary: %s\n',bundleDir);
catch exception
    out.metadata.status = 'failed';
    out.metadata.elapsedSeconds = toc(started);
    out.failure.identifier = exception.identifier;
    out.failure.message = exception.message;
    checkpoint(out,bundleDir);
    rethrow(exception);
end
end

function T = paired_estimates(group,dataset)
T = table('Size',[0 8],'VariableTypes', ...
    {'cell','cell','double','double','double','double','double','double'}, ...
    'VariableNames',{'recording','measure','nA','nB','nEdges','A','B','BminusA'});
if isempty(group.subjects), return; end
band = find(strcmp(group.bandNames,'alpha'),1);
left = find(ismember(group.channelLabels,dataset.labels(dataset.coupledLeft)));
right = find(ismember(group.channelLabels,dataset.labels(dataset.coupledRight)));
assert(~isempty(band) && numel(left) == numel(dataset.coupledLeft) && ...
    numel(right) == numel(dataset.coupledRight), ...
    'run_pipeline_nochange:missingLabels','Expected alpha and planted channel labels.');
measures = {'dwpli','plv','coh'};
for s = 1:numel(group.subjects)
    row = find(strcmp(group.trialCounts.recording,group.subjects{s}));
    assert(isscalar(row),'run_pipeline_nochange:trialCounts','Missing or duplicate paired trial counts.');
    for m = 1:numel(measures)
        name = measures{m};
        a = group.A.(name)(s,left,right,band);
        b = group.B.(name)(s,left,right,band);
        assert(all(isfinite(a(:))) && all(isfinite(b(:))), ...
            'run_pipeline_nochange:nonfinite','Nonfinite value on a preselected edge.');
        T(end+1,:) = {group.subjects{s},name,group.trialCounts.nA(row), ...
            group.trialCounts.nB(row),numel(a),mean(a(:)),mean(b(:)),mean(b(:))-mean(a(:))}; %#ok<AGROW>
    end
end
end

function fresh_directory(path)
assert(~isfile(path),'run_pipeline_nochange:existingOutput','Output path is a file.');
if isfolder(path)
    entries = dir(path);
    assert(~any(~ismember({entries.name},{'.','..'})), ...
        'run_pipeline_nochange:existingOutput','Use a fresh empty folder; preserve earlier outputs.');
else
    mkdir(path);
end
end

function checkpoint(out,folder)
% Saved after each stage, so a late failure keeps the completed core results.
save(fullfile(folder,'pipeline_control.mat'),'out','-v7');
end
