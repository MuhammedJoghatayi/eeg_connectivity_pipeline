function group = extract_group_contrast(cfg, subjects)
%EXTRACT_GROUP_CONTRAST Stack one contrast across the included recordings.
%
%   group = extract_group_contrast(cfg)
%   group = extract_group_contrast(cfg, subjects)
%
% With no SUBJECTS argument the per-recording results written by
% run_pipeline are read from cfg.paths.derivatives. SUBJECTS may also be
% passed directly as a struct array with fields id, qc and conn.
%
% Returns
%   group.contrastName, group.condA, group.condB
%   group.subjects       ids that entered the contrast
%   group.excluded       table of id and reason
%   group.channelLabels, group.bandNames, group.measures
%   group.A.<measure>    nSubjects x nChannels x nChannels x nBands
%   group.B.<measure>    likewise, for condB
%   group.trialCounts    table of id, nA, nB
%
% A recording enters only if QC included it and both conditions survived.
% In a within-subject contrast, a recording with one side only would shift
% the group difference without adding a pair. If no recording qualifies,
% that's an error listing every exclusion.
%
% in extensions/stats with their own settings, so no statistical default
% hides in the matrix stacking.

if nargin < 2 || isempty(subjects)
    subjects = load_subject_results(cfg);
end

condA = cfg.contrast.condA;
condB = cfg.contrast.condB;

included  = {};
kept      = {};
excludedId = {};
excludedReason = {};

for k = 1:numel(subjects)
    id = subjects(k).id;

    if ~subjects(k).qc.include
        excludedId{end+1}     = id; %#ok<AGROW>
        excludedReason{end+1} = strjoin(subjects(k).qc.reasons, '; '); %#ok<AGROW>
        continue;
    end

    [okA, entryA] = find_condition(subjects(k).conn, condA);
    [okB, entryB] = find_condition(subjects(k).conn, condB);

    if ~okA || ~okB
        missing = {};
        if ~okA, missing{end+1} = condA; end %#ok<AGROW>
        if ~okB, missing{end+1} = condB; end %#ok<AGROW>
        excludedId{end+1}     = id; %#ok<AGROW>
        excludedReason{end+1} = sprintf('no usable connectivity for %s', ...
                                        strjoin(missing, ' and ')); %#ok<AGROW>
        continue;
    end

    included{end+1} = id; %#ok<AGROW>
    kept{end+1}     = struct('id', id, 'A', entryA, 'B', entryB, ...
                             'conn', subjects(k).conn); %#ok<AGROW>
end

group.contrastName = cfg.contrast.name;
group.condA        = condA;
group.condB        = condB;
group.subjects     = included(:);
group.excluded     = table(excludedId(:), excludedReason(:), ...
                           'VariableNames', {'recording', 'reason'});

if isempty(kept)
    reasons = strjoin(cellfun(@(id, why) sprintf('%s (%s)', id, why), ...
                      excludedId, excludedReason, 'UniformOutput', false), '; ');
    error('extract_group_contrast:noSubjects', ...
          'No recording has usable %s and %s. Excluded: %s', condA, condB, reasons);
end

reference = kept{1}.conn;
metadataFields = {'channelLabels', 'bandNames', 'measures'};
for f = 1:numel(metadataFields)
    if ~isfield(reference, metadataFields{f})
        error('extract_group_contrast:missingMetadata', ...
              '%s is missing connectivity metadata %s.', kept{1}.id, metadataFields{f});
    end
end
group.channelLabels = reference.channelLabels;
group.bandNames     = reference.bandNames;
group.measures      = reference.measures;

nSubjects = numel(kept);
nChannels = numel(reference.channelLabels);
nBands    = numel(reference.bandNames);

for m = 1:numel(group.measures)
    measure = group.measures{m};
    group.A.(measure) = nan(nSubjects, nChannels, nChannels, nBands);
    group.B.(measure) = nan(nSubjects, nChannels, nChannels, nBands);
end

nA = zeros(nSubjects, 1);
nB = zeros(nSubjects, 1);

for k = 1:nSubjects
    entry = kept{k};

    if ~isfield(entry.conn, 'channelLabels') ...
            || ~isequal(entry.conn.channelLabels, reference.channelLabels)
        error('extract_group_contrast:channelMismatch', ...
              ['%s channelLabels do not exactly match %s, including order. ' ...
               'Use a common montage and channel order before stacking.'], ...
              entry.id, kept{1}.id);
    end
    if ~isfield(entry.conn, 'bandNames') ...
            || ~isequal(entry.conn.bandNames, reference.bandNames)
        error('extract_group_contrast:bandMismatch', ...
              '%s bandNames do not exactly match %s, including order.', ...
              entry.id, kept{1}.id);
    end
    if ~isfield(entry.conn, 'measures') ...
            || ~isequal(entry.conn.measures, reference.measures)
        error('extract_group_contrast:measureMismatch', ...
              '%s measures do not exactly match %s, including order.', ...
              entry.id, kept{1}.id);
    end

    nA(k) = entry.A.nTrials;
    nB(k) = entry.B.nTrials;

    for m = 1:numel(group.measures)
        measure = group.measures{m};
        validate_matrix(entry.A, measure, nChannels, nBands, entry.id);
        validate_matrix(entry.B, measure, nChannels, nBands, entry.id);
        group.A.(measure)(k, :, :, :) = entry.A.(measure);
        group.B.(measure)(k, :, :, :) = entry.B.(measure);
    end
end

group.trialCounts = table(included(:), nA, nB, ...
                          'VariableNames', {'recording', 'nA', 'nB'});

if cfg.verbose
    fprintf('  group contrast %s: %d recording(s) included, %d excluded\n', ...
            group.contrastName, numel(included), numel(excludedId));
    for k = 1:numel(excludedId)
        fprintf('    %s: %s\n', excludedId{k}, excludedReason{k});
    end
end

end

% =========================================================================

function validate_matrix(entry, measure, nChannels, nBands, id)
% Check both conditions before MATLAB can reshape or expand a wrong array.

if ~isfield(entry, measure)
    error('extract_group_contrast:missingMeasure', ...
          '%s condition %s has no %s matrix.', id, entry.label, measure);
end
matrix = entry.(measure);
% size(matrix, 3) is 1 for a single band; size(matrix) omits trailing ones.
if ~isnumeric(matrix) || ndims(matrix) > 3 ...
        || size(matrix, 1) ~= nChannels || size(matrix, 2) ~= nChannels ...
        || size(matrix, 3) ~= nBands
    error('extract_group_contrast:matrixSizeMismatch', ...
          '%s condition %s %s must be [%d x %d x %d]; got %s.', ...
          id, entry.label, measure, nChannels, nChannels, nBands, mat2str(size(matrix)));
end

end

% -------------------------------------------------------------------------

function [ok, entry] = find_condition(conn, label)
% Locate a condition's connectivity entry, if it was computed at all.

ok = false;
entry = struct();

if isempty(conn) || ~isfield(conn, 'results') || isempty(conn.results)
    return;
end

hit = find(strcmp({conn.results.label}, label), 1);
if isempty(hit) || conn.results(hit).skipped
    return;
end

entry = conn.results(hit);
ok = true;

end

% -------------------------------------------------------------------------

function subjects = load_subject_results(cfg)
% Read the per-recording result files written by run_pipeline.

folder = fullfile(cfg.paths.derivatives, 'subjects');
listing = dir(fullfile(folder, '*.mat'));

if isempty(listing)
    error('extract_group_contrast:noResults', ...
          'No per-recording results found in %s. Run the pipeline first.', folder);
end

subjects = struct('id', {}, 'qc', {}, 'conn', {});
for k = 1:numel(listing)
    loaded = load(fullfile(folder, listing(k).name));
    subjects(k).id   = loaded.result.id;
    subjects(k).qc   = loaded.result.qc;
    if isfield(loaded.result, 'conn')
        subjects(k).conn = loaded.result.conn;
    else
        subjects(k).conn = [];
    end
end

end
