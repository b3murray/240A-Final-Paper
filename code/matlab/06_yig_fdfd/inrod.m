function r = inrod(X, Y, rad)
% 1 inside any rod of the square lattice (period 1) with centres at (n + 1/2, m + 1/2), else 0
dx = X - (floor(X) + 0.5); dy = Y - (floor(Y) + 0.5);
r = double(dx.^2 + dy.^2 < rad^2);
end
