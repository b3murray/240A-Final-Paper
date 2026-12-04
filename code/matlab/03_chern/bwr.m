function m = bwr(n)
% blue - white - red diverging colour map
if nargin < 1, n = 256; end
t = linspace(-1, 1, n)';
m = [min(1, 1 + t), 1 - abs(t), min(1, 1 - t)];
m = 0.15 + 0.85*m;
end
