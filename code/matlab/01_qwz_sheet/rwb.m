function m = rwb(n)
% blue - white - red diverging map (negative = blue, positive = red)
if nargin < 1, n = 256; end
t = linspace(-1, 1, n)';
b = [0.13 0.40 0.75]; r = [0.75 0.10 0.15];
m = zeros(n, 3);
for i = 1:n
  if t(i) < 0, m(i, :) = (1 + t(i))*[1 1 1] - t(i)*b; else, m(i, :) = (1 - t(i))*[1 1 1] + t(i)*r; end
end
end
