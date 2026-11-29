function metrics = compute_graph_metrics_bct(connMat, densities, opts)
%COMPUTE_GRAPH_METRICS_BCT Graph metrics using the Brain Connectivity Toolbox.
%
%   metrics = compute_graph_metrics_bct(connMat, densities, opts)
%
% INPUTS
%   connMat    square, undirected connectivity matrix
%   densities  proportional edge densities in (0,1)
%   opts       struct with fields
%                negativeWeightPolicy   'zero' or 'error'
%                symmetryTolerance
%                modularityRepeats
%                smallWorld.enabled
%                smallWorld.nRandom
%                smallWorld.rewireIterations
%
% OUTPUT
%   metrics.qc
%       input diagnostics, including any negative dWPLI truncation
%   metrics.weighted
%       unthresholded weighted descriptors: node strength, mean strength,
%       weighted clustering and weighted global efficiency
%   metrics.thresholded(k)
%       topological metrics at each proportional density
%
% Notes:
%
%   The unthresholded weighted values are descriptive. Topology comes from
%   the proportionally thresholded graphs; check it across the density
%   range, not at one threshold.
%
%   Path length and small-world sigma are NaN when the thresholded graph is
%   disconnected. There's no minimum-spanning-tree repair: it would change
%   the observed topology.

if nargin < 3 || isempty(opts)
    opts = struct();
end
opts = fill_defaults(opts);
require_bct(opts.smallWorld.enabled);

W = double(connMat);
if ndims(W) ~= 2 || size(W, 1) ~= size(W, 2)
    error('compute_graph_metrics_bct:notSquare', ...
          'Connectivity input must be a square two-dimensional matrix.');
end
n = size(W, 1);
if n < 3
    error('compute_graph_metrics_bct:tooSmall', ...
          'Graph analysis requires at least three nodes.');
end

if ~isnumeric(densities) || isempty(densities) || any(~isfinite(densities)) ...
        || any(densities <= 0) || any(densities >= 1)
    error('compute_graph_metrics_bct:badDensities', ...
          'densities must be finite values strictly between 0 and 1.');
end
densities = double(densities(:)');
if any(diff(densities) <= 0)
    error('compute_graph_metrics_bct:densityOrder', ...
          'densities must be unique and strictly increasing.');
end

% ---- validate and prepare the weighted matrix ---------------------------
diagMask = logical(eye(n));
offMask = ~diagMask;
finiteOff = isfinite(W(offMask));
if ~all(finiteOff)
    error('compute_graph_metrics_bct:nonfinite', ...
          'Connectivity contains nonfinite off-diagonal values.');
end

% The diagonal isn't part of the graph. Zero it before the symmetry check,
% so the QC numbers describe real edges only.
W(diagMask) = 0;
WT = W';
asymmetry = max(abs(W(offMask) - WT(offMask)));
if isempty(asymmetry)
    asymmetry = 0;
end
if asymmetry > opts.symmetryTolerance
    error('compute_graph_metrics_bct:asymmetric', ...
          'Connectivity is asymmetric by %.3g (tolerance %.3g).', ...
          asymmetry, opts.symmetryTolerance);
end
W = (W + W') / 2;
W(diagMask) = 0;

upperMask = triu(true(n), 1);
negativeMask = upperMask & W < 0;
negativeCount = sum(negativeMask(:));
negativeFraction = negativeCount / (n * (n - 1) / 2);
if negativeCount > 0
    switch lower(opts.negativeWeightPolicy)
        case 'zero'
            W(W < 0) = 0;
        case 'error'
            error('compute_graph_metrics_bct:negativeWeights', ...
                  ['Connectivity contains %d negative undirected edge(s). ' ...
                   'The configured policy is error.'], negativeCount);
        otherwise
            error('compute_graph_metrics_bct:badNegativePolicy', ...
                  'negativeWeightPolicy must be ''zero'' or ''error''.');
    end
end

if ~any(W(upperMask) > 0)
    error('compute_graph_metrics_bct:noPositiveEdges', ...
          'Connectivity contains no positive off-diagonal edge weights.');
end

metrics.qc.nNodes = n;
metrics.qc.maxAsymmetry = asymmetry;
metrics.qc.negativeEdgeCount = negativeCount;
metrics.qc.negativeEdgeFraction = negativeFraction;
metrics.qc.negativeWeightPolicy = lower(opts.negativeWeightPolicy);

% ---- unthresholded weighted descriptors --------------------------------
nodeStrength = strengths_und(W);
nodeStrength = nodeStrength(:);
weightedClustering = clustering_coef_wu(W);
weightedClustering = weightedClustering(:);

metrics.weighted.nodeStrength = nodeStrength;
metrics.weighted.meanStrength = mean(nodeStrength);
metrics.weighted.nodeClustering = weightedClustering;
metrics.weighted.meanClustering = mean(weightedClustering);
metrics.weighted.globalEfficiency = efficiency_wei(W);

% ---- thresholded topology -----------------------------------------------
blank = struct( ...
    'targetDensity', NaN, ...
    'achievedDensity', NaN, ...
    'nEdges', NaN, ...
    'nodeDegree', [], ...
    'meanDegree', NaN, ...
    'nodeClustering', [], ...
    'meanClustering', NaN, ...
    'globalEfficiency', NaN, ...
    'connected', false, ...
    'largestComponentFraction', NaN, ...
    'characteristicPathLength', NaN, ...
    'modularityQ', NaN, ...
    'nModules', NaN, ...
    'partition', [], ...
    'smallWorldGamma', NaN, ...
    'smallWorldLambda', NaN, ...
    'smallWorldSigma', NaN, ...
    'nRandomRequested', 0, ...
    'nRandomUsable', 0);
metrics.thresholded = repmat(blank, 1, numel(densities));

for d = 1:numel(densities)
    target = densities(d);
    Wthr = threshold_proportional(W, target);
    A = double(Wthr > 0);
    A(1:(n + 1):end) = 0;

    [achievedDensity, ~, nEdges] = density_und(A);
    degree = degrees_und(A);
    degree = degree(:);
    binaryClustering = clustering_coef_bu(A);
    binaryClustering = binaryClustering(:);

    t = blank;
    t.targetDensity = target;
    t.achievedDensity = achievedDensity;
    t.nEdges = nEdges;
    t.nodeDegree = degree;
    t.meanDegree = mean(degree);
    t.nodeClustering = binaryClustering;
    t.meanClustering = mean(binaryClustering);
    t.globalEfficiency = efficiency_bin(A);

    [components, componentSizes] = get_components(A); %#ok<AGROW>
    if isempty(componentSizes)
        t.largestComponentFraction = 0;
        t.connected = false;
    else
        t.largestComponentFraction = max(componentSizes) / n;
        t.connected = numel(componentSizes) == 1 && componentSizes(1) == n;
    end

    if t.connected
        D = distance_bin(A);
        [t.characteristicPathLength, ~, ~, ~, ~] = charpath(D, 0, 0);
    end

    if nEdges > 0
        bestQ = -Inf;
        bestPartition = [];
        for rep = 1:opts.modularityRepeats
            [partition, Q] = community_louvain(Wthr, 1, [], 'modularity');
            if isfinite(Q) && Q > bestQ
                bestQ = Q;
                bestPartition = partition;
            end
        end
        if isfinite(bestQ)
            t.modularityQ = bestQ;
            t.partition = bestPartition(:);
            t.nModules = numel(unique(bestPartition));
        end
    end

    if opts.smallWorld.enabled && t.connected && isfinite(t.characteristicPathLength) ...
            && t.characteristicPathLength > 0 && t.meanClustering > 0
        t.nRandomRequested = opts.smallWorld.nRandom;
        [gamma, lambda, sigma, usable] = small_world_sigma( ...
            A, t.meanClustering, t.characteristicPathLength, opts.smallWorld);
        t.smallWorldGamma = gamma;
        t.smallWorldLambda = lambda;
        t.smallWorldSigma = sigma;
        t.nRandomUsable = usable;
    end

    metrics.thresholded(d) = t;
end

end

% =========================================================================

function opts = fill_defaults(opts)

if ~isfield(opts, 'negativeWeightPolicy') || isempty(opts.negativeWeightPolicy)
    opts.negativeWeightPolicy = 'error';
end
if ~isfield(opts, 'symmetryTolerance') || isempty(opts.symmetryTolerance)
    opts.symmetryTolerance = 1e-10;
end
if ~isfield(opts, 'modularityRepeats') || isempty(opts.modularityRepeats)
    opts.modularityRepeats = 20;
end
if ~isfield(opts, 'smallWorld') || isempty(opts.smallWorld)
    opts.smallWorld = struct();
end
if ~isfield(opts.smallWorld, 'enabled') || isempty(opts.smallWorld.enabled)
    opts.smallWorld.enabled = false;
end
if ~isfield(opts.smallWorld, 'nRandom') || isempty(opts.smallWorld.nRandom)
    opts.smallWorld.nRandom = 100;
end
if ~isfield(opts.smallWorld, 'rewireIterations') || isempty(opts.smallWorld.rewireIterations)
    opts.smallWorld.rewireIterations = 5;
end

if ~isscalar(opts.modularityRepeats) || opts.modularityRepeats < 1 ...
        || opts.modularityRepeats ~= floor(opts.modularityRepeats)
    error('compute_graph_metrics_bct:badModularityRepeats', ...
          'modularityRepeats must be a positive integer.');
end
if ~isscalar(opts.smallWorld.nRandom) || opts.smallWorld.nRandom < 1 ...
        || opts.smallWorld.nRandom ~= floor(opts.smallWorld.nRandom)
    error('compute_graph_metrics_bct:badRandomCount', ...
          'smallWorld.nRandom must be a positive integer.');
end
if ~isscalar(opts.smallWorld.rewireIterations) || opts.smallWorld.rewireIterations < 1 ...
        || opts.smallWorld.rewireIterations ~= floor(opts.smallWorld.rewireIterations)
    error('compute_graph_metrics_bct:badRewireIterations', ...
          'smallWorld.rewireIterations must be a positive integer.');
end

end

% -------------------------------------------------------------------------

function require_bct(needSmallWorld)

needed = {'threshold_proportional', 'strengths_und', 'clustering_coef_wu', ...
          'efficiency_wei', 'density_und', 'degrees_und', ...
          'clustering_coef_bu', 'efficiency_bin', 'get_components', ...
          'distance_bin', 'charpath', 'community_louvain'};
if needSmallWorld
    needed{end + 1} = 'randmio_und_connected';
end

missing = {};
for k = 1:numel(needed)
    if exist(needed{k}, 'file') ~= 2
        missing{end + 1} = needed{k}; %#ok<AGROW>
    end
end
if ~isempty(missing)
    error('compute_graph_metrics_bct:missingBCT', ...
          'Brain Connectivity Toolbox function(s) missing: %s', strjoin(missing, ', '));
end

end

% -------------------------------------------------------------------------

function [gamma, lambda, sigma, usable] = small_world_sigma(A, observedC, observedL, sw)
% Degree-preserving, connected binary nulls. The connected null is used because
% characteristic path length is not defined here for disconnected graphs.

ccRand = nan(sw.nRandom, 1);
pathRand = nan(sw.nRandom, 1);

for r = 1:sw.nRandom
    [R, ~] = randmio_und_connected(A, sw.rewireIterations);
    ccRand(r) = mean(clustering_coef_bu(R));
    Dr = distance_bin(R);
    [pathRand(r), ~, ~, ~, ~] = charpath(Dr, 0, 0);
end

valid = isfinite(ccRand) & ccRand > 0 & isfinite(pathRand) & pathRand > 0;
usable = sum(valid);
gamma = NaN;
lambda = NaN;
sigma = NaN;

% Need at least 80% usable nulls; normalizing by a few survivors could be
% biased when the degree sequence is hard to randomize.
required = max(10, ceil(0.80 * sw.nRandom));
if usable < required
    return;
end

meanC = mean(ccRand(valid));
meanL = mean(pathRand(valid));
if meanC <= 0 || meanL <= 0
    return;
end

gamma = observedC / meanC;
lambda = observedL / meanL;
if lambda > 0
    sigma = gamma / lambda;
end

end
