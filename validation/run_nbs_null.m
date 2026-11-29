function out = run_nbs_null(outputDir, nDatasets)
%RUN_NBS_NULL Family-wise rejection rate of the custom NBS under a symmetric null.
%
%   out = run_nbs_null()                  % 200 datasets into <repo>/derivatives/nbs_null
%   out = run_nbs_null(outputDir)
%   out = run_nbs_null(outputDir, 3)      % quick execution check (same seeds, first 3)
%
% Each dataset is a 12-unit, 6-node, 2-band contrast with population mean
% zero and sign symmetry within units; edges and bands are correlated (see
% symmetric_null). One dataset contributes one outcome: rejected if any
% observed component has within-contrast family p <= 0.05. Base MATLAB only.
% The exact reference checks of nbs_signflip live in tests/test_statistics.m.
%
% Writes null_datasets.csv, null_summary.csv and nbs_null.mat. The output
% folder must be new or empty.

repoRoot = fileparts(fileparts(mfilename('fullpath')));
if nargin < 1 || isempty(outputDir)
    outputDir = fullfile(repoRoot, 'derivatives', 'nbs_null');
end
p = protocol();
if nargin >= 2 && ~isempty(nDatasets)
    validateattributes(nDatasets, {'numeric'}, {'scalar', 'integer', 'positive'});
    p.nDatasets = nDatasets;
end
addpath(fullfile(repoRoot, 'extensions', 'stats'));
require_empty_folder(outputDir);
previous = rng; restore = onCleanup(@() rng(previous)); %#ok<NASGU>

out.protocol = p;
out.matlab = version;
out.tObserved = zeros(p.nNodes, p.nNodes, 2, p.nDatasets);
out.nullMax = nan(p.options.nPermutations, p.nDatasets);
out.components = cell(p.nDatasets, 1);
rows = cell(p.nDatasets, 1);
timer = tic;
for r = 1:p.nDatasets
    dataSeed = p.dataSeedBase + r;
    permutationSeed = p.permutationSeedBase + r;
    X = symmetric_null(p, dataSeed);
    rng(permutationSeed, 'twister');
    actual = nbs_signflip(X, p.channelLabels, p.bandNames, p.options);
    assert(all(isfinite(actual.tObserved(:))) && all(isfinite(actual.nullMax)), ...
        'run_nbs_null:nonfinite', 'Nonfinite result in a continuous Gaussian null dataset.');
    out.tObserved(:, :, :, r) = actual.tObserved;
    out.nullMax(:, r) = actual.nullMax;
    out.components{r} = actual.components;

    row.replication = r;
    row.dataSeed = dataSeed;
    row.permutationSeed = permutationSeed;
    row.nObservedComponents = numel(actual.components);
    row.minPWithinContrast = 1;   % no component implies no rejection
    if ~isempty(actual.components)
        row.minPWithinContrast = min([actual.components.pFWE_withinContrast]);
    end
    row.rejected = row.minPWithinContrast <= p.options.alpha;
    rows{r} = row;
    if mod(r, 25) == 0 || r == p.nDatasets
        fprintf('%d/%d null datasets (%.1f min).\n', r, p.nDatasets, toc(timer)/60);
    end
end

out.datasets = struct2table(vertcat(rows{:}), 'AsArray', true);
out.summary = rejection_summary(out.datasets.rejected, p.options.alpha);
writetable(out.datasets, fullfile(outputDir, 'null_datasets.csv'));
writetable(out.summary, fullfile(outputDir, 'null_summary.csv'));
save(fullfile(outputDir, 'nbs_null.mat'), 'out', '-v7');
fprintf('Family-wise rejection: %d/%d = %.4f; Wilson 95%% CI [%.4f, %.4f].\n', ...
    out.summary.nRejected, out.summary.nDatasets, out.summary.rejectionRate, ...
    out.summary.ciLow, out.summary.ciHigh);
end

function p = protocol()
p.nUnits = 12;
p.nNodes = 6;
p.bandNames = {'alpha', 'beta'};
p.channelLabels = arrayfun(@(k) sprintf('N%d', k), 1:p.nNodes, 'UniformOutput', false);
p.options.primaryThresholdT = 3.1;
p.options.nPermutations = 999;
p.options.alpha = 0.05;
p.options.tail = 'two-sided';
p.options.componentStatistic = 'extent';
p.options.correctAcrossBands = true;
p.nDatasets = 200;
p.dataSeedBase = 61006000;          % dataset r uses base + r (twister)
p.permutationSeedBase = 71006000;
end

function X = symmetric_null(p, seed)
% D(s,i,j,b) = sqrt(.2)*g(s) + sqrt(.1)*(u(s,i)+u(s,j)) + sqrt(.2)*e(s,i,j)
%              + sqrt(.4)*v(s,i,j,b), all factors independent standard normal.
rng(seed, 'twister');
g = randn(p.nUnits, 1);
u = randn(p.nUnits, p.nNodes);
X = zeros(p.nUnits, p.nNodes, p.nNodes, 2);
for i = 1:p.nNodes
    for j = i+1:p.nNodes
        e = randn(p.nUnits, 1);
        for b = 1:2
            v = sqrt(.2)*g + sqrt(.1)*(u(:, i)+u(:, j)) + ...
                sqrt(.2)*e + sqrt(.4)*randn(p.nUnits, 1);
            X(:, i, j, b) = v;
            X(:, j, i, b) = v;
        end
    end
end
end

function T = rejection_summary(rejected, alpha)
% Rejection rate with a 95% Wilson score interval.
n = numel(rejected); k = sum(rejected); rate = k/n;
z = 1.959963984540054;
denom = 1 + z^2/n;
center = (rate + z^2/(2*n))/denom;
half = z*sqrt(rate*(1-rate)/n + z^2/(4*n^2))/denom;
T = table(n, k, rate, max(0, center-half), min(1, center+half), alpha, ...
    'VariableNames', {'nDatasets', 'nRejected', 'rejectionRate', 'ciLow', 'ciHigh', 'nominalAlpha'});
end

function require_empty_folder(path)
if isfile(path)
    error('run_nbs_null:existingOutput', 'Output path is a file.');
end
if isfolder(path)
    entries = dir(path);
    if any(~ismember({entries.name}, {'.', '..'}))
        error('run_nbs_null:existingOutput', ...
              'Output folder is not empty; choose a new folder to keep earlier results.');
    end
else
    mkdir(path);
end
end
