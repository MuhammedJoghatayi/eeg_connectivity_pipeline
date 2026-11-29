function template = prepare_source_template(scfg)
%PREPARE_SOURCE_TEMPLATE Load and map FieldTrip template source geometry.
%
%   template = prepare_source_template(cfg.source)
%
% Returns a struct containing a standard BEM head model, MNI source model,
% standard template electrodes, and atlas-derived ROI masks over the source
% grid. All geometry is converted to millimeters.

require_function('ft_defaults');
require_function('ft_read_headmodel');
require_function('ft_read_sens');
require_function('ft_read_atlas');
require_function('ft_sourceinterpolate');
require_function('ft_convert_units');
ft_defaults;

ftRoot = fileparts(which('ft_defaults'));
headmodelFile = fullfile(ftRoot, 'template', 'headmodel', scfg.headmodelTemplate);
electrodeFile = fullfile(ftRoot, 'template', 'electrode', scfg.electrodeTemplate);
sourcemodelFile = fullfile(ftRoot, 'template', 'sourcemodel', scfg.sourcemodelTemplate);
atlasFile = fullfile(ftRoot, 'template', 'atlas', scfg.atlasTemplate);

for item = {headmodelFile, electrodeFile, sourcemodelFile, atlasFile}
    if ~isfile(item{1})
        error('prepare_source_template:missingTemplate', 'Template file not found: %s', item{1});
    end
end

headmodel = ft_read_headmodel(headmodelFile);
headmodel = ft_convert_units(headmodel, 'mm');

electrodes = ft_read_sens(electrodeFile);
electrodes = ft_convert_units(electrodes, 'mm');

raw = load(sourcemodelFile);
if isfield(raw, 'sourcemodel')
    sourcemodel = raw.sourcemodel;
elseif isfield(raw, 'grid')
    sourcemodel = raw.grid;
else
    f = fieldnames(raw);
    sourcemodel = raw.(f{1});
end
sourcemodel = ft_convert_units(sourcemodel, 'mm');
if ~isfield(sourcemodel, 'coordsys') || isempty(sourcemodel.coordsys)
    sourcemodel.coordsys = 'mni';
end

atlas = ft_read_atlas(atlasFile);
atlas = ft_convert_units(atlas, 'mm');
if ~isfield(atlas, 'coordsys') || isempty(atlas.coordsys)
    atlas.coordsys = 'mni';
end

cfg = [];
cfg.interpmethod = 'nearest';
cfg.parameter = 'tissue';
sourceAtlas = ft_sourceinterpolate(cfg, atlas, sourcemodel);
if ~isfield(sourceAtlas, 'tissue')
    error('prepare_source_template:atlasInterpolation', ...
          'Atlas interpolation did not produce a tissue label per source point.');
end

tissue = sourceAtlas.tissue(:);
nSources = size(sourcemodel.pos, 1);
if numel(tissue) ~= nSources
    error('prepare_source_template:atlasSizeMismatch', ...
          'Atlas/source-model size mismatch (%d vs %d).', numel(tissue), nSources);
end

inside = true(nSources, 1);
if isfield(sourcemodel, 'inside') && ~isempty(sourcemodel.inside)
    if islogical(sourcemodel.inside)
        inside = sourcemodel.inside(:);
    else
        inside = false(nSources, 1);
        inside(sourcemodel.inside) = true;
    end
end

nRoi = numel(scfg.rois);
roiMask = false(nRoi, nSources);
roiLabels = cell(nRoi, 1);
roiSourceCounts = zeros(nRoi, 1);

for r = 1:nRoi
    roiLabels{r} = scfg.rois(r).name;
    members = scfg.rois(r).members;
    if ischar(members) || isstring(members)
        members = cellstr(members);
    end
    for m = 1:numel(members)
        idx = find(strcmp(atlas.tissuelabel, members{m}));
        if isempty(idx)
            error('prepare_source_template:unknownROI', ...
                  'AAL label "%s" was not found for ROI "%s".', ...
                  members{m}, scfg.rois(r).name);
        end
        roiMask(r, :) = roiMask(r, :) | (tissue' == idx(1));
    end
    roiMask(r, :) = roiMask(r, :) & inside';
    roiSourceCounts(r) = sum(roiMask(r, :));
    if roiSourceCounts(r) < scfg.minSourcesPerROI
        error('prepare_source_template:emptyROI', ...
              'ROI "%s" contains %d usable source points; minimum is %d.', ...
              roiLabels{r}, roiSourceCounts(r), scfg.minSourcesPerROI);
    end
end

template.headmodel = headmodel;
template.electrodes = electrodes;
template.sourcemodel = sourcemodel;
template.roiMask = roiMask;
template.roiLabels = roiLabels;
template.roiSourceCounts = roiSourceCounts;
template.atlasName = 'AAL';
template.files = struct('headmodel', headmodelFile, 'electrodes', electrodeFile, ...
                        'sourcemodel', sourcemodelFile, 'atlas', atlasFile);

end

function require_function(name)
if exist(name, 'file') ~= 2 && exist(name, 'builtin') ~= 5
    error('prepare_source_template:missingDependency', ...
          'FieldTrip function "%s" is not available.', name);
end
end
