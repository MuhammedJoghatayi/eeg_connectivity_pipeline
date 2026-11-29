function [qValues, rejected] = fdr_bh(pValues, alpha)
%FDR_BH Benjamini-Hochberg adjusted p-values and rejection mask.

if nargin < 2 || isempty(alpha)
    alpha = 0.05;
end
p = double(pValues(:));
qValues = nan(size(p));
rejected = false(size(p));
valid = isfinite(p) & p >= 0 & p <= 1;
if ~any(valid)
    qValues = reshape(qValues, size(pValues));
    rejected = reshape(rejected, size(pValues));
    return;
end

pv = p(valid);
[mSorted, order] = sort(pv);
m = numel(mSorted);
adj = mSorted .* m ./ (1:m)';
for k = (m - 1):-1:1
    adj(k) = min(adj(k), adj(k + 1));
end
adj = min(adj, 1);
qv = zeros(m, 1);
qv(order) = adj;
qValues(valid) = qv;
rejected(valid) = qv <= alpha;

qValues = reshape(qValues, size(pValues));
rejected = reshape(rejected, size(pValues));

end
