function [x, y] = tri_lattice(a, W)
% points of a triangular lattice (period a) covering the square [-W, W]^2
n = ceil(W/a) + 2; m = ceil(W/(a*sqrt(3)/2)) + 2;
[i, j] = meshgrid(-n:n, -m:m);
x = a*(i + 0.5*mod(j, 2)); y = a*sqrt(3)/2*j;
k = abs(x) <= W + a & abs(y) <= W + a; x = x(k); y = y(k);
end
