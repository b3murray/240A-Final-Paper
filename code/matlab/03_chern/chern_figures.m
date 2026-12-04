%% chern_figures.m
% 2D Chern number pictures for the QWZ model (Asboth et al., Ch. 6):
%   H(k) = d(k).sigma,  d = ( sin kx, sin ky, u + cos kx + cos ky ),  E = +-|d|
% The Brillouin zone is a torus (kx and ky are both periodic). The unit vector
% dhat = d/|d| maps that torus onto the unit sphere. The Chern number counts how many
% times the image wraps the sphere (signed). Output:
%   chern_torus_to_sphere.png : BZ torus, and the image of its k-grid on the sphere for
%                               u = 1 (wraps once) and u = 3 (only a cap, does not wrap)
% Berry curvature and C vs u are in chern_numerical_check.m.
% Runs in MATLAB and GNU Octave (tested in Octave).
clear; close all;
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', 'common'));
dfun = @(kx, ky, u) cat(3, sin(kx), sin(ky), u + cos(kx) + cos(ky));

%% ---------- 1. torus -> sphere ----------
f = figure('Position', [50 50 1600 560], 'Color', 'w', 'Visible', 'off');
nk = 24; kl = linspace(-pi, pi, nk+1); kf = linspace(-pi, pi, 200);
% (a) torus
ax = axes('Position', [0.02 0.08 0.30 0.78]); hold on;
R = 2; r = 0.8;
[P, T] = ndgrid(kf, kf);
surf((R + r*cos(T)).*cos(P), (R + r*cos(T)).*sin(P), r*sin(T), 'FaceColor', [0.86 0.89 0.94], 'EdgeColor', 'none');
for a = kl(1:4:end)  % grid lines
  plot3((R + r*cos(kf)).*cos(a), (R + r*cos(kf)).*sin(a), r*sin(kf), '-', 'Color', [0.15 0.25 0.50], 'LineWidth', 0.8);
  plot3((R + r*cos(a)).*cos(kf), (R + r*cos(a)).*sin(kf), r*sin(a)*ones(size(kf)), '-', 'Color', [0.55 0.55 0.55], 'LineWidth', 0.8);
end
axis equal off; view(-30, 40);
title({'Brillouin zone = torus', 'blue lines: fixed k_x (k_y runs around),  grey lines: fixed k_y'}, 'FontSize', 11);
% (b),(c) images on the sphere
us = [1 3];
for j = 1:2
  u = us(j);
  ax = axes('Position', [0.33 + (j-1)*0.33, 0.08, 0.32, 0.78]); hold on;
  [Xs, Ys, Zs] = sphere(60);
  surf(Xs, Ys, Zs, 'FaceColor', [0.92 0.92 0.92], 'EdgeColor', 'none', 'FaceAlpha', 0.35);
  % image of the k-grid: one curve per fixed kx (ky runs all the way round), coloured by kx,
  % plus black curves for a few fixed ky. Drawn as lines so overlapping sheets stay readable.
  kxl = linspace(-pi, pi, 33);
  for a = kxl(1:end-1)
    d = normalize3(dfun(a*ones(size(kf)), kf, u));
    plot3(d(:,:,1), d(:,:,2), d(:,:,3), '-', 'Color', [0.15 0.25 0.50], 'LineWidth', 0.9);
  end
  for a = kl(1:4:end)
    d = normalize3(dfun(kf, a*ones(size(kf)), u));
    plot3(d(:,:,1), d(:,:,2), d(:,:,3), '-', 'Color', [0.55 0.55 0.55], 'LineWidth', 0.6);
  end
  plot3([0 0], [0 0], [-1.25 1.25], 'k--');
  plot3(0, 0, 1, 'k^', 'MarkerFaceColor', 'k'); plot3(0, 0, -1, 'kv', 'MarkerFaceColor', 'k');
  text(0, 0, 1.38, 'north pole', 'HorizontalAlignment', 'center');
  text(0, 0, -1.38, 'south pole', 'HorizontalAlignment', 'center');
  axis equal off; view(-30, 20); axis([-1.2 1.2 -1.2 1.2 -1.45 1.45]);
  C = qwz_chern(u, 60);
  if C ~= 0
    msg = 'curves cover the whole sphere (wraps once)';
  else
    msg = 'curves stay in a cap near the north pole: the south pole is never reached';
  end
  title({sprintf('u = %g:  image of the k-grid under dhat(k),  C = %+d', u, C), msg}, 'FontSize', 11);
end
print(f, fullfile(here, 'chern_torus_to_sphere.png'), '-dpng', '-r150'); close(f);

disp('Chern sphere figure written.');
