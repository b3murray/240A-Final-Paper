function m = wellmap(n)
% dark blue (deep well) -> light yellow (flat); replaces parula, which Octave lacks
if nargin < 1, n = 256; end
t = linspace(0, 1, n)';
m = [0.10 + 0.88*t, 0.15 + 0.80*t, 0.45 + 0.35*t - 0.45*t.^2];
m = min(max(m, 0), 1);
end
