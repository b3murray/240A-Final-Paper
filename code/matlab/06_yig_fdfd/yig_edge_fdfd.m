%% yig_edge_fdfd.m
% Photonic chiral edge state in MATLAB: a frequency-domain (FDFD) Maxwell solver for a 2D
% photonic crystal of magnetized YIG rods (Wang, Chong, Joannopoulos & Soljacic, Nature 461, 772 (2009)).
% Port of python/photonic/phc.py (verified there against Wang 2009: band Chern numbers 0, +1, -2).
%
% Equation (TM: Ez on the grid, H in the plane, units a = 1, c = 1, time dependence exp(-i w t)):
%     curl( mu^-1 curl Ez ) - w^2 eps Ez = source,     mu = [[mu, i*kappa], [-i*kappa, mu]] in the rods
% Discretization: Yee grid, A = C' * N * C with C = [d/dy ; -d/dx] (forward differences),
% N = inverse mu tensor sampled at the Hx and Hy points (off-diagonal terms coupled by a 4-point
% average), stretched-coordinate PML on all four sides, sub-pixel averaging of eps and mu^-1.
%
% Structure: top half = YIG rod crystal (eps 15, r = 0.11a, mu 14, kappa = +12.4 -> gap Chern number +1);
% bottom half = plain dielectric rods (eps 7, r = 0.31a, no magnet, Chern number 0) whose gap covers the YIG gap.
% Interface along y = 0. Defect: a thin metal (PEC) plate across the interface, from y = -2a to y = +3a.
% Source: a point current at the interface, frequency f = w a / (2 pi c) = 0.545 (inside both gaps).
% Cases: kappa = +12.4, kappa = -12.4 (magnetic field reversed), kappa = 0 (no time-reversal breaking).
% Output: field snapshots at several phases of the cycle (= times t within one period) and GIFs.
% Runs in MATLAB and GNU Octave (tested in Octave; one solve is about a minute and a few GB of RAM).
clear; close all;
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(here, fullfile(here, '..', 'common'));

RES = 20;  h = 1/RES;            % grid points per lattice constant a
Lx = 30;  Ly = 16;               % domain (in a), including the PML
npml = 2*RES; sigma = 30;        % PML thickness (2a) and strength
f = 0.545; w = 2*pi*f;
x = -Lx/2 + h*(0:Lx*RES-1);  y = -Ly/2 + h*(0:Ly*RES-1);
Nx = numel(x); Ny = numel(y); N = Nx*Ny;
xsrc = -8; ysrc = 0;             % source position
xpec = 1;  ypec = [-2 3];        % PEC plate: x = 1 (between rod columns), y from -2 to 3
cases = struct('name', {'kappa_plus', 'kappa_minus', 'kappa_zero'}, 'kappa', {12.4, -12.4, 0}, ...
               'label', {'YIG, kappa = +12.4 (B up)', 'YIG, kappa = -12.4 (B reversed)', 'YIG, kappa = 0 (no magnetization)'});

%% geometry: material index map (1 air, 2 YIG rod, 3 dielectric rod), rods centred at (n+1/2, m+1/2)
geom = @(X, Y) 1 + (Y >= 0).*inrod(X, Y, 0.11) + 2*(Y < 0).*inrod(X, Y, 0.31);

summary = {};
for c = 1:numel(cases)
  cs = cases(c);
  % materials: [w (eps), t (mu), g (kappa)]
  M = [1 1 0; 15 14 cs.kappa; 7 1 0];
  d = M(:,2).^2 - M(:,3).^2;
  nus = [M(:,2)./d, -1i*M(:,3)./d, M(:,2)./d];         % inverse of [[t, i g], [-i g, t]]
  [X, Y] = ndgrid(x, y);
  S = 4; off = ((1:S) - 0.5)/S - 0.5;                    % sub-pixel averaging, S x S samples
  epsN = zeros(Nx, Ny); nuHx = zeros(Nx, Ny, 3); nuHy = nuHx;
  for a = off, for b = off
    epsN = epsN + reshape(M(geom(X + a*h, Y + b*h), 1), Nx, Ny);
    i1 = geom(X + a*h, Y + h/2 + b*h); i2 = geom(X + h/2 + a*h, Y + b*h);
    for q = 1:3
      nuHx(:,:,q) = nuHx(:,:,q) + reshape(nus(i1, q), Nx, Ny);
      nuHy(:,:,q) = nuHy(:,:,q) + reshape(nus(i2, q), Nx, Ny);
    end
  end, end
  epsN = epsN/S^2; nuHx = nuHx/S^2; nuHy = nuHy/S^2;

  % ---- operators (column-major: index = ix + (iy-1)*Nx) ----
  Ix = speye(Nx); Iy = speye(Ny);
  sxp = spdiags(ones(Nx,1), 1, Nx, Nx); syp = spdiags(ones(Ny,1), 1, Ny, Ny);   % hard wall at the ends
  sxm = sxp.';
  Dx = kron(Iy, (sxp - Ix)/h);  Dy = kron((syp - Iy)/h, Ix);
  P  = 0.25*kron(Iy + syp, Ix + sxm);                  % Hy points -> Hx points
  [sxn, sxh] = pml_profile(Nx, npml, sigma, w);  [syn, syh] = pml_profile(Ny, npml, sigma, w);
  Sxn = spdiags(kron(ones(Ny,1), 1./sxn), 0, N, N);  Sxh = spdiags(kron(ones(Ny,1), 1./sxh), 0, N, N);
  Syn = spdiags(kron(1./syn, ones(Nx,1)), 0, N, N);  Syh = spdiags(kron(1./syh, ones(Nx,1)), 0, N, N);
  C  = [Syh*Dy; -(Sxh*Dx)];
  Ct = [Syn*Dy', -(Sxn*Dx')];
  Nxx = spdiags(reshape(nuHx(:,:,1), [], 1), 0, N, N);
  Nyy = spdiags(reshape(nuHy(:,:,3), [], 1), 0, N, N);
  Nxy = 0.5*(spdiags(reshape(nuHx(:,:,2), [], 1), 0, N, N)*P + P*spdiags(reshape(nuHy(:,:,2), [], 1), 0, N, N));
  Nm = [Nxx, Nxy; Nxy', Nyy];
  A = Ct*Nm*C - w^2*spdiags(epsN(:), 0, N, N);

  % ---- PEC plate: Ez = 0 on it (remove those unknowns) ----
  pec = abs(X - xpec) < h/2 & Y >= ypec(1) & Y <= ypec(2);
  keep = find(~pec(:));
  src = zeros(N, 1);
  [~, ix] = min(abs(x - xsrc)); [~, iy] = min(abs(y - ysrc));
  src(ix + (iy-1)*Nx) = 1/h^2;
  tic;
  Ez = zeros(N, 1);
  Ez(keep) = A(keep, keep) \ src(keep);
  Ez = reshape(Ez, Nx, Ny);
  fprintf('%s: solved %d unknowns in %.0f s\n', cs.name, numel(keep), toc);

  % ---- numbers: where did the light go? (|Ez|^2 in strips along the interface, outside the PML) ----
  I = abs(Ez).^2;
  inner = abs(X) < Lx/2 - 2.5 & abs(Y) < Ly/2 - 2.5;
  band = inner & abs(Y) < 1.5;
  right = sum(I(band & X > xsrc + 2 & X < xpec - 1)); left = sum(I(band & X < xsrc - 2));
  beyond = sum(I(band & X > xpec + 1));
  bulk = sum(I(inner & abs(Y) > 3 & abs(X - xsrc) > 2));
  line = sprintf(['%s: intensity along the interface, right of source %.3g, left of source %.3g ' ...
                  '(ratio %.1f); past the plate %.3g; deep bulk %.3g'], cs.name, right, left, right/left, beyond, bulk);
  fprintf('%s\n', line); summary{end+1} = line; %#ok<SAGROW>
  save(fullfile(here, ['yig_' cs.name '.mat']), 'Ez', 'x', 'y', 'f', 'xsrc', 'ysrc', 'xpec', 'ypec', 'cs', 'line');

  plot_yig(here, cs.name);
end
fid = fopen(fullfile(here, 'yig_summary.txt'), 'w'); fprintf(fid, '%s\n', summary{:}); fclose(fid);

