function m = rwb_map(n)
% blue - white - red diverging map (negative = blue, positive = red)
if nargin < 1, n = 256; end
t = linspace(-1, 1, n)'; b = [0.13 0.40 0.75]; r = [0.75 0.10 0.15];
m = (t < 0).*((1 + t)*[1 1 1] - t*b) + (t >= 0).*((1 - t)*[1 1 1] + t*r);
end
