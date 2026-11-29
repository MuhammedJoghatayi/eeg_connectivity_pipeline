function status = setup(cfg)
%SETUP Add this repository to the path and check the dependencies.
%
%   setup
%   status = setup(cfg)
%
% Adds the repository folders (core, extensions, synthetic data, validation,
% tests), adds EEGLAB, FieldTrip and BCT from cfg.paths when given,
% initializes EEGLAB and FieldTrip, and reports which dependencies were found.
% Dependencies are listed in README.md. A missing one stops the code that
% needs it.
%

if nargin < 1
    cfg = struct();
end

repoRoot = fileparts(mfilename('fullpath'));
addpath(repoRoot);
addpath(fullfile(repoRoot, 'pipeline'));
addpath(genpath(fullfile(repoRoot, 'extensions')));
addpath(fullfile(repoRoot, 'synthetic'));
addpath(fullfile(repoRoot, 'validation'));
addpath(fullfile(repoRoot, 'tests'));

% ---- optional explicit toolbox locations --------------------------------
if isfield(cfg, 'paths') && isfield(cfg.paths, 'eeglab') && ~isempty(cfg.paths.eeglab)
    addpath(cfg.paths.eeglab);
end
if isfield(cfg, 'paths') && isfield(cfg.paths, 'fieldtrip') && ~isempty(cfg.paths.fieldtrip)
    addpath(cfg.paths.fieldtrip);
end
if isfield(cfg, 'paths') && isfield(cfg.paths, 'bct') && ~isempty(cfg.paths.bct)
    addpath(genpath(cfg.paths.bct));
end

% ---- initialize EEGLAB and FieldTrip -----------------------------------
if exist('eeglab', 'file') == 2
    evalc('eeglab(''nogui'')');          % also puts the plugins on the path
end
if exist('ft_defaults', 'file') == 2
    evalc('ft_defaults');
end

% ---- report -------------------------------------------------------------
checks = { ...
    'EEGLAB',                  'pop_importdata'; ...
    'EEGLAB resampling',       'pop_resample'; ...
    'EEGLAB filtering',        'pop_eegfiltnew'; ...
    'clean_rawdata',           'clean_rawdata'; ...
    'Picard ICA',              'picard'; ...
    'ICLabel',                 'iclabel'; ...
    'FieldTrip',               'ft_freqanalysis'; ...
    'FieldTrip connectivity',  'ft_connectivityanalysis'; ...
    'FieldTrip selection',     'ft_selectdata'};

status = struct('name', {}, 'probe', {}, 'found', {}, 'required', {});
for k = 1:size(checks, 1)
    status(k).name  = checks{k, 1};
    status(k).probe = checks{k, 2};
    status(k).found = exist(checks{k, 2}, 'file') == 2 || ...
                      exist(checks{k, 2}, 'builtin') == 5;
    status(k).required = true;
end

status(end + 1).name  = 'Signal Processing Toolbox';
status(end).probe = 'bandpass';
status(end).found = exist('bandpass', 'file') == 2;
status(end).required = true;

% Match preprocess_eeg's electrode lookup, template file included: finding
% DIPFIT doesn't mean the template file is there.
status(end + 1).name = 'DIPFIT standard electrode template';
status(end).probe = 'dipfit/pop_dipfit_settings + standard template';
status(end).found = false;
status(end).required = true;
if isfield(cfg, 'paths') && isfield(cfg.paths, 'channelLocations') ...
        && ~isempty(cfg.paths.channelLocations)
    status(end).name = 'Channel montage';
    status(end).probe = cfg.paths.channelLocations;
    status(end).found = exist(cfg.paths.channelLocations, 'file') == 2;
else
    dipfitPath = which('dipfit');
    if isempty(dipfitPath)
        dipfitPath = which('pop_dipfit_settings');
    end
    if ~isempty(dipfitPath)
        candidates = { ...
            fullfile(fileparts(dipfitPath), 'standard_BESA', 'standard-10-5-cap385.elp'), ...
            fullfile(fileparts(dipfitPath), 'standard_BEM', 'elec', 'standard_1005.elc')};
        for k = 1:numel(candidates)
            if exist(candidates{k}, 'file') == 2
                status(end).probe = candidates{k};
                status(end).found = true;
                break;
            end
        end
    end
end

status(end + 1).name  = 'Brain Connectivity Toolbox';
status(end).probe = 'community_louvain';
status(end).found = exist('community_louvain', 'file') == 2;
status(end).required = false;

missing  = {status(~[status.found] & [status.required]).name};
optional = {status(~[status.found] & ~[status.required]).name};

if nargout == 0 || isfield(cfg, 'verbose')
    fprintf('EEG connectivity pipeline - dependency check\n');
    for k = 1:numel(status)
        if status(k).found
            mark = 'ok     ';
        elseif status(k).required
            mark = 'MISSING';
        else
            mark = 'absent ';
        end
        fprintf('  %s  %-26s (%s)\n', mark, status(k).name, status(k).probe);
    end
    if isempty(missing)
        fprintf('All required dependencies present.\n');
    else
        fprintf('Missing: %s\n', strjoin(missing, ', '));
    end
    if ~isempty(optional)
        fprintf('Optional, extensions only: %s\n', strjoin(optional, ', '));
    end
end

if nargout == 0
    clear status;
end

end
