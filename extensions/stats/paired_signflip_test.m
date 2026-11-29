function out = paired_signflip_test(values, nPermutations)
%PAIRED_SIGNFLIP_TEST Two-sided one-sample sign-flip permutation test.
%
% VALUES are already within-recording contrast scores. The null is that their
% distribution is symmetric around zero. Every value must be finite.

values = double(values(:));
if any(~isfinite(values))
    error('paired_signflip_test:nonfinite', ...
          'Contrast values must be finite; drop incomplete recordings before the test.');
end
n = numel(values);
if n < 2
    error('paired_signflip_test:tooFew', 'At least two finite contrast values are required.');
end
if nargin < 2 || isempty(nPermutations) || nPermutations < 1
    error('paired_signflip_test:badPermutations', 'nPermutations must be >= 1.');
end

out.n = n;
out.mean = mean(values);
out.median = median(values);
out.sd = std(values, 0);
out.tObserved = one_sample_t(values);
if out.sd == 0
    if out.mean == 0
        out.dz = 0;
    else
        out.dz = sign(out.mean) * Inf;
    end
else
    out.dz = out.mean / out.sd;
end

% Enumerate every sign pattern when that fits in the budget; otherwise draw
% random flips. In exact mode the observed pattern (all signs +) is one of
% those enumerated, so p needs no +1; the Monte Carlo branch adds it.
maxExactN = 15;
space = Inf;
if n <= maxExactN
    space = 2^n;
end
if isfinite(space) && space <= (nPermutations + 1)
    nullT = zeros(space, 1);
    for code = 0:(space - 1)
        bits = bitget(uint32(code), 1:n);
        signs = 2 * double(bits(:)) - 1;
        nullT(code + 1) = abs(one_sample_t(values .* signs));
    end
    out.nPermutations = space;
    out.exact = true;
    out.pPermutation = sum(nullT >= abs(out.tObserved)) / space;
else
    nullT = zeros(nPermutations, 1);
    for p = 1:nPermutations
        signs = 2 * (rand(n, 1) >= 0.5) - 1;
        nullT(p) = abs(one_sample_t(values .* signs));
    end
    out.nPermutations = nPermutations;
    out.exact = false;
    out.pPermutation = (1 + sum(nullT >= abs(out.tObserved))) / (nPermutations + 1);
end

out.nullAbsT95 = empirical_quantile(nullT, 0.95);

end

function t = one_sample_t(x)
mu = mean(x);
s = std(x, 0);
if s == 0
    if mu == 0
        t = 0;
    else
        t = sign(mu) * Inf;
    end
else
    t = mu / (s / sqrt(numel(x)));
end
end

function q = empirical_quantile(x, prob)
x = sort(x(:));
if isempty(x)
    q = NaN;
    return;
end
idx = max(1, min(numel(x), ceil(prob * numel(x))));
q = x(idx);
end
