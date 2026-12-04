%% chern_numerical_check.m
% Numerical check of the QWZ Chern numbers (Asboth et al., Ch. 6):
%   H(k) = d(k).sigma,  d = ( sin kx, sin ky, u + cos kx + cos ky ),  E = +-|d|
% Outputs:
%   chern_berry_curvature.png : Berry curvature of the lower band over the BZ for u = 1 and u = 3,
%                               two independent ways (solid-angle formula and lattice plaquettes)
%   chern_vs_u.png            : Chern number vs u, with the bulk gap
% Printed: numerical Chern numbers. Runs in MATLAB and GNU Octave (tested in Octave).
clear; close all;
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', 'common'));
dfun = @(kx, ky, u) cat(3, sin(kx), sin(ky), u + cos(kx) + cos(ky));

%% ---------- 2. Berry curvature ----------
Nk = 120; k = 2*pi*((0:Nk-1) + 0.5)/Nk - pi; dk = 2*pi/Nk;
sx = [0 1; 1 0]; sy = [0 -1i; 1i 0]; sz = [1 0; 0 -1];
f = figure('Position', [50 50 1300 1000], 'Color', 'w', 'Visible', 'off', 'Colormap', bwr(256));
fprintf('Chern number of the lower band (three methods):\n');
for j = 1:2
  u = us(j);
  [KX, KY] = ndgrid(k, k);
  % (i) solid-angle formula for the lower band: F = -(1/2) dhat . (d_kx dhat x d_ky dhat)
  % (ii) lattice plaquettes: F = angle(product of overlaps around each small square)/dk^2
  % Both use the sign convention of Asboth et al. Eq. (6.5): C = +1 for 0 < u < 2.
  h = 1e-5;
  n = @(kx, ky) normalize3(dfun(kx, ky, u));
  N0 = n(KX, KY);
  Nx = (n(KX + h, KY) - n(KX - h, KY))/(2*h);
  Ny = (n(KX, KY + h) - n(KX, KY - h))/(2*h);
  Fsa = -0.5*sum(N0.*cross(Nx, Ny, 3), 3);
  C1 = sum(Fsa(:))*dk^2/(2*pi);
  % (ii) lattice plaquettes (Fukui-Hatsugai-Suzuki): Berry phase around each small square
  V = zeros(2, Nk, Nk);
  for a = 1:Nk
    for b = 1:Nk
      H = sin(k(a))*sx + sin(k(b))*sy + (u + cos(k(a)) + cos(k(b)))*sz;
      [vec, E] = eig(H); [~, o] = sort(real(diag(E))); V(:, a, b) = vec(:, o(1));
    end
  end
  Fpl = zeros(Nk);
  for a = 1:Nk
    for b = 1:Nk
      a1 = mod(a, Nk) + 1; b1 = mod(b, Nk) + 1;
      Fpl(a, b) = angle((V(:,a,b)'*V(:,a1,b))*(V(:,a1,b)'*V(:,a1,b1))* ...
                         (V(:,a1,b1)'*V(:,a,b1))*(V(:,a,b1)'*V(:,a,b)))/dk^2;
    end
  end
  C2 = sum(Fpl(:))*dk^2/(2*pi);
  C3 = qwz_chern(u, 40);
  fprintf('  u = %g: solid-angle integral %.4f, plaquette sum %.4f, qwz_chern %+d\n', u, C1, C2, C3);
  lim = max(abs(Fsa(:)));
  for m = 1:2
    if m == 1, F = Fsa; lab = 'solid-angle formula'; Cn = C1; else, F = Fpl; lab = 'lattice plaquettes'; Cn = C2; end
    subplot(2, 2, 2*(j-1) + m);
    imagesc(k, k, F.'); axis xy; axis image; caxis([-lim lim]); colorbar;
    set(gca, 'XTick', [-pi 0 pi], 'XTickLabel', {'-\pi', '0', '\pi'}, 'YTick', [-pi 0 pi], 'YTickLabel', {'-\pi', '0', '\pi'});
    xlabel('k_x'); ylabel('k_y');
    title({sprintf('u = %g, Berry curvature (%s)', u, lab), sprintf('integral / 2\\pi = %.4f', Cn)}, 'FontSize', 11);
  end
end
print(f, fullfile(here, 'chern_berry_curvature.png'), '-dpng', '-r140'); close(f);

%% ---------- 3. C vs u ----------
uu = -3.5:0.05:3.5; Cu = zeros(size(uu)); gap = zeros(size(uu));
[KX, KY] = ndgrid(linspace(-pi, pi, 81));
for i = 1:numel(uu)
  if min(abs(abs(uu(i)) - [0 2])) < 1e-9, Cu(i) = NaN; else, Cu(i) = qwz_chern(uu(i), 30); end
  D = dfun(KX, KY, uu(i)); gap(i) = 2*min(min(sqrt(sum(D.^2, 3))));
end
f = figure('Position', [50 50 900 420], 'Color', 'w', 'Visible', 'off');
[axs, h1, h2] = plotyy(uu, Cu, uu, gap);
set(h1, 'Color', 'k', 'LineWidth', 1.8, 'Marker', '.', 'MarkerSize', 10);
set(h2, 'Color', [0.85 0.35 0.1], 'LineWidth', 1.2);
set(axs(1), 'YLim', [-1.5 1.5], 'YTick', -1:1, 'YColor', 'k');
set(axs(2), 'YColor', [0.85 0.35 0.1]);
ylabel(axs(1), 'Chern number C'); ylabel(axs(2), 'bulk gap');
xlabel('u'); grid on;
title('QWZ: the Chern number only changes where the bulk gap closes (u = -2, 0, 2)', 'FontSize', 11);
print(f, fullfile(here, 'chern_vs_u.png'), '-dpng', '-r150'); close(f);
disp('Chern figures written.');
