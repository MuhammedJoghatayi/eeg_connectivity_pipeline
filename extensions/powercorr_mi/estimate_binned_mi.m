function out = estimate_binned_mi(x, y, nBins, biasCorrection, clampNonnegative)
%ESTIMATE_BINNED_MI Equiprobable-bin mutual information in bits.
%
%   out = estimate_binned_mi(x, y, nBins)
%
% OUT contains:
%   rawBits          plug-in mutual information
%   correctedBits    bias-corrected estimate
%   biasBits         rawBits - correctedBits before optional clamping
%   nSamples         finite paired samples
%   occupiedX/Y/Joint number of occupied bins
%
% The default correction is Miller-Madow, applied to each entropy:
% I = H(X)+H(Y)-H(X,Y). No permutation test or p-value.

if nargin < 4 || isempty(biasCorrection), biasCorrection = 'miller-madow'; end
if nargin < 5 || isempty(clampNonnegative), clampNonnegative = true; end

x = double(x(:));
y = double(y(:));
if numel(x) ~= numel(y)
    error('estimate_binned_mi:lengthMismatch', 'x and y must have equal length.');
end
keep = isfinite(x) & isfinite(y);
x = x(keep); y = y(keep);
N = numel(x);
if N < 2
    error('estimate_binned_mi:tooFewSamples', 'At least two finite paired samples are required.');
end
if ~isscalar(nBins) || nBins < 2 || nBins ~= round(nBins)
    error('estimate_binned_mi:badBins', 'nBins must be an integer >= 2.');
end

bx = equiprobable_bins(x, nBins);
by = equiprobable_bins(y, nBins);

jointCounts = accumarray([bx by], 1, [nBins nBins]);
pxCounts = sum(jointCounts, 2);
pyCounts = sum(jointCounts, 1);

pJoint = jointCounts / N;
px = pxCounts / N;
py = pyCounts / N;

raw = 0;
for i = 1:nBins
    for j = 1:nBins
        p = pJoint(i,j);
        if p > 0 && px(i) > 0 && py(j) > 0
            raw = raw + p * log2(p / (px(i) * py(j)));
        end
    end
end

Kx = sum(pxCounts > 0);
Ky = sum(pyCounts > 0);
Kxy = sum(jointCounts(:) > 0);

switch lower(char(biasCorrection))
    case {'none','off'}
        corrected = raw;
    case {'miller-madow','millermadow','mm'}
        % H_MM = H_ML + (K-1)/(2*N*ln(2)).
        correction = (Kx + Ky - Kxy - 1) / (2 * N * log(2));
        corrected = raw + correction;
    otherwise
        error('estimate_binned_mi:badCorrection', ...
              'Unknown bias correction: %s', char(biasCorrection));
end

unclamped = corrected;
if clampNonnegative
    corrected = max(0, corrected);
end

out.rawBits = raw;
out.correctedBits = corrected;
out.biasBits = raw - unclamped;
out.nSamples = N;
out.occupiedX = Kx;
out.occupiedY = Ky;
out.occupiedJoint = Kxy;
out.nBins = nBins;
out.biasCorrection = char(biasCorrection);
out.clamped = clampNonnegative && unclamped < 0;

end

% -------------------------------------------------------------------------
function b = equiprobable_bins(x, nBins)
% Rank-based approximately equiprobable bins with tied values kept together.
N = numel(x);
[sorted, order] = sort(x);
avgRank = zeros(N,1);
i = 1;
while i <= N
    j = i;
    while j < N && sorted(j+1) == sorted(i)
        j = j + 1;
    end
    r = (i + j) / 2;
    avgRank(order(i:j)) = r;
    i = j + 1;
end
b = ceil(avgRank * nBins / N);
b = min(nBins, max(1, b));
end
