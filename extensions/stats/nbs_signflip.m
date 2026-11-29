function out = nbs_signflip(diffData, channelLabels, bandNames, opts)
%NBS_SIGNFLIP Self-contained paired Network-Based Statistic.
%
% DIFFDATA: nSubjects x nNodes x nNodes x nBands contrast matrices.
% The function thresholds the edge-wise one-sample t statistic, forms
% connected components separately for positive and negative effects, and uses
% subject-wise sign flips. The null maximum is taken across both signs and,
% by default, across all bands supplied in this call.
%
% Components are undirected. Needs neither the NBS toolbox nor BCT.

validate_inputs(diffData, channelLabels, bandNames, opts);
[nSubjects, nNodes, ~, nBands] = size4(diffData);

tObserved = zeros(nNodes, nNodes, nBands);
observed = struct([]);
componentCounter = 0;
for b = 1:nBands
    T = edge_t_matrix(squeeze(diffData(:, :, :, b)));
    tObserved(:, :, b) = T;
    comps = threshold_components(T, opts.primaryThresholdT, opts.tail, ...
                                 opts.componentStatistic);
    for k = 1:numel(comps)
        componentCounter = componentCounter + 1;
        c = comps(k);
        c.componentId = componentCounter;
        c.band = bandNames{b};
        c.bandIndex = b;
        observed = append_struct(observed, c);
    end
end

nullMax = zeros(opts.nPermutations, 1);
for p = 1:opts.nPermutations
    signs = 2 * (rand(nSubjects, 1) >= 0.5) - 1;
    maxStat = 0;
    for b = 1:nBands
        X = squeeze(diffData(:, :, :, b));
        Xp = X .* reshape(signs, [nSubjects 1 1]);
        T = edge_t_matrix(Xp);
        comps = threshold_components(T, opts.primaryThresholdT, opts.tail, ...
                                     opts.componentStatistic);
        if ~isempty(comps)
            bandMax = max([comps.statistic]);
            maxStat = max(maxStat, bandMax);
        end
        if ~opts.correctAcrossBands
            % The default runner doesn't use this mode; it's kept for tests and
            % special cases. If off, call once per band.
            if nBands > 1
                error('nbs_signflip:bandCorrectionOff', ...
                      'When correctAcrossBands=false, call nbs_signflip with one band at a time.');
            end
        end
    end
    nullMax(p) = maxStat;
end

for k = 1:numel(observed)
    observed(k).pFWE_withinContrast = ...
        (1 + sum(nullMax >= observed(k).statistic)) / (opts.nPermutations + 1);
    observed(k).significantWithinContrast = ...
        observed(k).pFWE_withinContrast <= opts.alpha;
end

out.nSubjects = nSubjects;
out.nNodes = nNodes;
out.nBands = nBands;
out.channelLabels = channelLabels(:);
out.bandNames = bandNames(:)';
out.thresholdT = opts.primaryThresholdT;
out.tail = opts.tail;
out.componentStatistic = opts.componentStatistic;
out.nPermutations = opts.nPermutations;
out.correctAcrossBands = opts.correctAcrossBands;
out.tObserved = tObserved;
out.components = observed;
out.nullMax = nullMax;
out.nullMax95 = empirical_quantile(nullMax, 0.95);

end

% =========================================================================

function validate_inputs(X, channelLabels, bandNames, opts)
if ~isnumeric(X) || ndims(X) > 4
    error('nbs_signflip:badData', 'diffData must be numeric [subject x node x node x band].');
end
[nSubjects, n1, n2, nBands] = size4(X);
if nSubjects < 2 || n1 ~= n2
    error('nbs_signflip:badData', 'diffData must contain >=2 subjects and square matrices.');
end
if numel(channelLabels) ~= n1 || numel(bandNames) ~= nBands
    error('nbs_signflip:badLabels', 'Channel/band labels do not match diffData dimensions.');
end
if any(~isfinite(X(:)))
    error('nbs_signflip:nonfinite', 'diffData contains NaN or Inf.');
end
for s = 1:nSubjects
    for b = 1:nBands
        W = squeeze(X(s, :, :, b));
        Wt = W';
        if max(abs(W(:) - Wt(:))) > 1e-9
            error('nbs_signflip:asymmetric', 'Every subject contrast matrix must be symmetric.');
        end
    end
end
required = {'primaryThresholdT','nPermutations','alpha','tail', ...
            'componentStatistic','correctAcrossBands'};
for k = 1:numel(required)
    if ~isfield(opts, required{k})
        error('nbs_signflip:badOptions', 'Missing opts.%s.', required{k});
    end
end
if opts.primaryThresholdT <= 0 || opts.nPermutations < 1
    error('nbs_signflip:badOptions', 'Threshold must be >0 and nPermutations >=1.');
end
if ~any(strcmp(opts.tail, {'two-sided','positive','negative'}))
    error('nbs_signflip:badOptions', 'tail must be two-sided, positive, or negative.');
end
if ~any(strcmp(opts.componentStatistic, {'extent','intensity'}))
    error('nbs_signflip:badOptions', 'componentStatistic must be extent or intensity.');
end
end

function T = edge_t_matrix(X)
% X: subject x node x node
nSubjects = size(X, 1);
mu = squeeze(mean(X, 1));
sd = squeeze(std(X, 0, 1));
T = zeros(size(mu));
normal = sd > 0;
T(normal) = mu(normal) ./ (sd(normal) ./ sqrt(nSubjects));
zeroSdNonzeroMean = (sd == 0) & (mu ~= 0);
T(zeroSdNonzeroMean) = sign(mu(zeroSdNonzeroMean)) .* Inf;
T = (T + T') / 2;
T(1:(size(T,1)+1):end) = 0;
end

function comps = threshold_components(T, threshold, tail, statisticType)
comps = struct([]);
if any(strcmp(tail, {'two-sided','positive'}))
    mask = triu(T >= threshold, 1);
    comps = collect_components(comps, T, mask, 1, statisticType);
end
if any(strcmp(tail, {'two-sided','negative'}))
    mask = triu(T <= -threshold, 1);
    comps = collect_components(comps, T, mask, -1, statisticType);
end
end

function comps = collect_components(comps, T, upperMask, signValue, statisticType)
n = size(T, 1);
A = upperMask | upperMask';
if ~any(A(:))
    return;
end
visited = false(n, 1);
for start = 1:n
    if visited(start) || ~any(A(start, :))
        continue;
    end
    queue = start;
    visited(start) = true;
    nodes = [];
    while ~isempty(queue)
        v = queue(1);
        queue(1) = [];
        nodes(end + 1) = v; %#ok<AGROW>
        nbr = find(A(v, :));
        new = nbr(~visited(nbr));
        visited(new) = true;
        queue = [queue new]; %#ok<AGROW>
    end
    subMask = upperMask(nodes, nodes);
    [ii, jj] = find(subMask);
    if isempty(ii)
        continue;
    end
    globalI = nodes(ii);
    globalJ = nodes(jj);
    edgeT = zeros(numel(globalI), 1);
    for e = 1:numel(globalI)
        edgeT(e) = T(globalI(e), globalJ(e));
    end
    c.sign = signValue;
    c.nodeIndices = nodes(:)';
    c.edgeI = globalI(:)';
    c.edgeJ = globalJ(:)';
    c.edgeT = edgeT(:)';
    c.nNodes = numel(nodes);
    c.nEdges = numel(edgeT);
    if strcmp(statisticType, 'extent')
        c.statistic = c.nEdges;
    else
        c.statistic = sum(abs(edgeT));
    end
    comps = append_struct(comps, c);
end
end

function rows = append_struct(rows, row)
if isempty(rows)
    rows = row;
else
    rows(end + 1) = row; %#ok<AGROW>
end
end

function q = empirical_quantile(x, prob)
x = sort(x(:));
if isempty(x)
    q = NaN;
else
    idx = max(1, min(numel(x), ceil(prob * numel(x))));
    q = x(idx);
end
end

function [a,b,c,d] = size4(X)
s = size(X);
s(end+1:4) = 1;
a=s(1); b=s(2); c=s(3); d=s(4);
end
