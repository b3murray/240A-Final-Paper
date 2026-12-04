%% photonic_geometry.m
% Geometry figures for the photonic part (no field solve here).
%  photonic_wells.png    : solid-state crystal potential wells next to a photonic crystal's
%                          permittivity "wells" (light collects where epsilon is high)
%  device_geometry.png   : top view of a QH ring as described in Bahari et al., Nat. Phys. 17, 700 (2021):
%                          PhC1 = square lattice (period p = 1084 nm) of four-armed star unit cells (non-trivial
%                          gap once TR symmetry is broken), PhC2 = triangular lattice of round air holes
%                          (period p/3 = 361.3 nm, trivial gap), etched in an InGaAsP multiple-quantum-well
%                          slab that is bonded on a flat YIG substrate, with B0 along +z.
%                          Plus a side cross-section and a unit-cell close-up.
% NOT given in the main text (Supplementary Information was not available): the star size,
% the air-hole radius and the slab thickness. They are set below as ASSUMED values and labelled so.
% The star is drawn as an InGaAsP island in air, the same choice as in the Meep model; set
% STAR_IS_HOLE = true to draw it as a star-shaped hole instead.
% Runs in MATLAB and GNU Octave (tested in Octave).
clear; close all;
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end

p      = 1084;          % PhC1 period (nm), from the paper
pt     = p/3;           % PhC2 period (nm), from the paper (361.3 nm)
R      = 6*p;           % ring radius used for the DRAWING only (fabricated rings are larger)
star_out = 0.36*p;      % ASSUMED star outer radius
star_in  = 0.15*p;      % ASSUMED star inner radius
r_hole   = 0.30*pt;     % ASSUMED PhC2 air-hole radius
t_slab   = 300;         % ASSUMED InGaAsP slab thickness (nm), for the cross-section only
STAR_IS_HOLE = false;

cIn = [0.20 0.40 0.65];  % InGaAsP (PhC2 region)
cSt = [0.75 0.20 0.15];  % InGaAsP star islands (PhC1)
cY  = [0.85 0.68 0.15];  % YIG
cAir = [1 1 1];

%% ---------------- 1. potential wells vs permittivity wells ----------------
f = figure('Position', [50 50 1500 560], 'Color', 'w', 'Visible', 'off');
[X, Y] = meshgrid(linspace(-2.5, 2.5, 401));
V = zeros(size(X));
for i = -4:4, for j = -4:4
  rr2 = (X - i).^2 + (Y - j).^2;
  V = V - exp(-sqrt(rr2)/0.25)./sqrt(rr2 + 0.01);   % strongly screened Coulomb well at each ion
end, end
subplot(1, 2, 1);
surf(X, Y, V, 'EdgeColor', 'none', 'FaceColor', 'interp'); colormap(gca, gray(256)); caxis([min(V(:)) max(V(:))]);
view(-35, 50); axis tight; box on;
xlabel('x (a)'); ylabel('y (a)'); zlabel('V(r)  (arb.)');
title({'Electron in a crystal: potential wells at the ions', 'Schroedinger: [-\nabla^2/2m + V(r)] \psi = E \psi   (units with h-bar = 1)'}, 'FontSize', 11);
subplot(1, 2, 2);
% Wang et al. 2009 rod lattice: epsilon = 15 rods, r = 0.11 a, in air (square lattice)
rr = 0.11; epsr = 15;
E = ones(size(X));
for i = -4:4, for j = -4:4
  E(((X - i).^2 + (Y - j).^2) < rr^2) = epsr;
end, end
surf(X, Y, -E, -E, 'EdgeColor', 'none', 'FaceColor', 'interp'); colormap(gca, gray(256)); caxis([-15 0]); set(gca, 'Color', [1 1 1]);
view(-35, 50); axis tight; box on;
xlabel('x (a)'); ylabel('y (a)'); zlabel('-\epsilon(r)');
title({'Light in a photonic crystal: "wells" where \epsilon is high (YIG rods, \epsilon = 15, r = 0.11a)', ...
       'Maxwell (TM): -\nabla^2 E_z = \epsilon(r) (\omega/c)^2 E_z'}, 'FontSize', 11);
print(f, fullfile(here, 'photonic_wells.png'), '-dpng', '-r150'); close(f);

%% ---------------- 2. device geometry ----------------
f = figure('Position', [50 50 1800 700], 'Color', 'w', 'Visible', 'off');
% ---- (a) top view of one ring: PhC1 disk inside PhC2 ----
ax1 = axes('Position', [0.02 0.08 0.36 0.80]); hold on;
W = R + 3*p;                                             % half-width of the drawn area
fill([-W W W -W], [-W -W W W], cY, 'EdgeColor', 'none');  % YIG seen through everything
% PhC2: InGaAsP slab with triangular air holes, outside the circle
th = linspace(0, 2*pi, 121);
fill([-W W W -W], [-W -W W W], cIn, 'EdgeColor', 'none');
fill(R*cos(th), R*sin(th), cY, 'EdgeColor', 'none');      % inside the ring: slab removed except stars
[hx, hy] = tri_lattice(pt, W);
out = sqrt(hx.^2 + hy.^2) > R + r_hole;
draw_circles(hx(out), hy(out), r_hole, cY);              % holes show the YIG underneath
% PhC1: star islands on a square lattice inside the circle
[sx, sy] = meshgrid((-ceil(R/p):ceil(R/p))*p);
in = sqrt(sx.^2 + sy.^2) < R - star_out;
draw_stars(sx(in), sy(in), star_out, star_in, cSt);
plot(R*cos(th), R*sin(th), 'k--', 'LineWidth', 1.5);
% arrows for edge-state circulation (ring 1: clockwise, per the paper)
for a0 = [30 150 270]*pi/180
  a1 = a0 - 0.25;
  plot(R*1.08*cos(linspace(a0, a1, 20)), R*1.08*sin(linspace(a0, a1, 20)), 'w-', 'LineWidth', 2.5);
  tip = R*1.08*[cos(a1) sin(a1)]; tg = [sin(a1) -cos(a1)]; nr = [cos(a1) sin(a1)];
  P = [tip + 0.5*p*tg; tip - 0.3*p*nr; tip + 0.3*p*nr];
  patch(P(:,1), P(:,2), 'w', 'EdgeColor', 'k');
end
plot([-W+0.5*p, -W+0.5*p+5000], [-W+0.6*p -W+0.6*p], 'k-', 'LineWidth', 3);
text(-W+0.5*p+2500, -W+1.2*p, '5 \mum', 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
axis equal off; axis([-W W -W W]);
title({'(a) Top view of one QH ring (drawn with R = 6p for visibility)', ...
       'red: PhC1 stars, square lattice p = 1084 nm   blue: PhC2, triangular air holes, p/3 = 361.3 nm', ...
       'gold: YIG seen through the openings.  White arrows: edge-state circulation (ring 1, clockwise)'}, 'FontSize', 10);
% ---- (b) close-up across the boundary ----
ax2 = axes('Position', [0.40 0.08 0.27 0.80]); hold on;
x0 = R; z = 2.2*p;
fill([x0-z x0+z x0+z x0-z], [-z -z z z], cY, 'EdgeColor', 'none');
fill([x0 x0+z x0+z x0], [-z -z z z], cIn, 'EdgeColor', 'none');
[hx, hy] = tri_lattice(pt, 3*z); hx = hx + x0;
k = hx > x0 + r_hole & hx < x0 + z + r_hole & abs(hy) < z + r_hole;
draw_circles(hx(k), hy(k), r_hole, cY);
[sx, sy] = meshgrid(-6:6); sx = sx*p + x0 - 0.5*p - p; sy = sy*p;
k = sx < x0 - star_out & sx > x0 - z - star_out & abs(sy) < z + star_out;
draw_stars(sx(k), sy(k), star_out, star_in, cSt);
plot([x0 x0], [-z z], 'k--', 'LineWidth', 1.5);
% dimension annotations
xs = x0 - 2*p - 0.5*p; ys = -1.5*p;                 % p marker between two star centres
plot([xs xs+p], [ys ys] + 0.5*p, 'k-', 'LineWidth', 2);
text(xs + p/2, ys + 0.5*p + 0.15*p, 'p = 1084 nm', 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'BackgroundColor', 'w');
xa = x0 + 0.5*pt + 2*pt; ya = 1.5*p;                 % p/3 marker in the PhC2 area
plot([xa xa+pt], [ya ya], 'k-', 'LineWidth', 2);
text(xa + pt/2, ya + 0.35*pt, 'p/3 = 361 nm', 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'BackgroundColor', 'w');
axis equal off; axis([x0-z x0+z -z z]);
title({'(b) Close-up across the boundary', 'star size and hole radius: ASSUMED (not in the main text)'}, 'FontSize', 10);
% ---- (c) side cross-section ----
ax3 = axes('Position', [0.70 0.18 0.29 0.62]); hold on;
L = 4*p; ts = t_slab;
fill([-L L L -L], [-900 -900 0 0], cY, 'EdgeColor', 'k');
text(0, -450, 'YIG substrate (magnetized by B_0)', 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
% slab: PhC1 part left (stars), PhC2 part right (holes)
for xc = (-3.5:1:-0.5)*p
  fill(xc + star_out*[-1 1 1 -1]*0.9, [0 0 ts ts], cSt, 'EdgeColor', 'k');
end
fill([0 L L 0], [0 0 ts ts], cIn, 'EdgeColor', 'k');
for xc = (pt/2):pt:L
  fill(xc + r_hole*[-1 1 1 -1], [0 0 ts ts], cAir, 'EdgeColor', 'k');
end
plot([0 0], [-950 ts + 250], 'k--');
text(-2*p, ts + 160, 'PhC1', 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
text(2*p, ts + 160, 'PhC2', 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
text(L*1.02, ts/2, {'InGaAsP MQW', 'slab (gain)'}, 'FontSize', 9);
% B field and pump
arrow2d(-3.6*p, -850, 0, 750, [0.1 0.1 0.6], 2, 180);
text(-3.5*p, -200, 'B_0 e_z (100 Oe)', 'Color', [0.1 0.1 0.6], 'FontWeight', 'bold');
arrow2d(-1.5*p, ts + 1300, 0, -800, [0 0.5 0], 2, 180);
text(-1.35*p, ts + 1150, 'pump 1064 nm', 'Color', [0 0.5 0]);
arrow2d(0.3*p, ts + 300, 0, 800, [0.6 0 0.6], 2, 180);
text(0.45*p, ts + 800, {'leaky emission', 'from the ring', '(OAM beam, ~1575 nm)'}, 'Color', [0.6 0 0.6]);
axis([-L L*1.35 -950 ts + 1500]); axis off;
title({'(c) Side cross-section at the boundary', sprintf('slab thickness drawn as %d nm (ASSUMED)', t_slab)}, 'FontSize', 10);
print(f, fullfile(here, 'device_geometry.png'), '-dpng', '-r150'); close(f);
disp('photonic geometry figures written.');
