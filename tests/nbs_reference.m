function out = nbs_reference(X, opts, signPatterns, exact)
%NBS_REFERENCE Independent NBS calculation, used only by the tests.
% Built from upper-edge arrays, residual sums of squares and MATLAB's
% graph/conncomp, so it shares no code with nbs_signflip (matrix t, std,
% BFS).
% SIGNPATTERNS is nUnits x nPatterns. EXACT requires all 2^n unique patterns;
% otherwise p uses the same plus-one Monte Carlo convention as nbs_signflip.

n = size(X, 1); nodes = size(X, 2); bands = size(X, 4);
assert(size(X, 3) == nodes && n >= 2 && all(isfinite(X(:))));
assert(size(signPatterns, 1) == n && size(signPatterns, 2) >= 1);
assert(all(signPatterns(:) == 1 | signPatterns(:) == -1));
assert(opts.correctAcrossBands || bands == 1);
if exact
    assert(n <= 12 && size(signPatterns, 2) == 2^n);
    assert(size(unique(signPatterns', 'rows'), 1) == 2^n);
end
[edgeI, edgeJ] = find(triu(true(nodes), 1));
edgeIndex = sub2ind([nodes nodes], edgeI, edgeJ);
values = cell(1, bands);
for b = 1:bands
    allValues = reshape(X(:, :, :, b), n, nodes*nodes);
    values{b} = allValues(:, edgeIndex);
end
[observed, observedT] = signed_components(values, ones(n,1), ...
    edgeI, edgeJ, nodes, opts);
nullByBand = zeros(size(signPatterns, 2), bands);
for p = 1:size(signPatterns, 2)
    components = signed_components(values, signPatterns(:,p), ...
        edgeI, edgeJ, nodes, opts);
    for b = 1:bands
        hit = [components.bandIndex] == b;
        if any(hit), nullByBand(p,b) = max([components(hit).statistic]); end
    end
end
out.tObserved = observedT;
out.nullByBand = nullByBand;
out.nullMax = max(nullByBand, [], 2);
for k = 1:numel(observed)
    count = sum(out.nullMax >= observed(k).statistic);
    if exact
        observed(k).pValue = count / size(signPatterns, 2);
    else
        observed(k).pValue = (count + 1) / (size(signPatterns, 2) + 1);
    end
end
out.components = observed;
out.exact = exact;
end

function [components, fullT] = signed_components(values, signs, edgeI, edgeJ, nodes, opts)
components = struct('bandIndex', {}, 'sign', {}, 'nodeIndices', {}, ...
    'edgeI', {}, 'edgeJ', {}, 'edgeT', {}, 'nNodes', {}, 'nEdges', {}, ...
    'statistic', {}, 'pValue', {});
fullT = zeros(nodes, nodes, numel(values));
directions = [1 -1];
if strcmp(opts.tail, 'positive'), directions = 1; end
if strcmp(opts.tail, 'negative'), directions = -1; end
n = numel(signs);
for b = 1:numel(values)
    Y = values{b} .* signs;
    location = sum(Y, 1) / n;
    residual = Y - location;
    se = sqrt(sum(residual.^2, 1) / (n*(n-1)));
    t = location ./ se;
    t(se == 0 & location == 0) = 0;
    T = zeros(nodes);
    T(sub2ind([nodes nodes], edgeI, edgeJ)) = t;
    fullT(:,:,b) = T + T';
    for direction = directions
        selected = find(direction*t >= opts.primaryThresholdT);
        if isempty(selected), continue; end
        G = graph(edgeI(selected), edgeJ(selected), [], nodes);
        groups = conncomp(G);
        activeGroups = unique(groups(edgeI(selected)));
        for group = activeGroups(:)'
            members = selected(groups(edgeI(selected)) == group);
            c.bandIndex = b;
            c.sign = direction;
            c.nodeIndices = find(groups == group);
            c.edgeI = edgeI(members)';
            c.edgeJ = edgeJ(members)';
            c.edgeT = t(members);
            c.nNodes = numel(c.nodeIndices);
            c.nEdges = numel(members);
            if strcmp(opts.componentStatistic, 'extent')
                c.statistic = numel(members);
            else
                c.statistic = sum(abs(t(members)));
            end
            c.pValue = NaN;
            components(end+1) = c; %#ok<AGROW>
        end
    end
end
end
