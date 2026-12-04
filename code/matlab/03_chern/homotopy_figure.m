%% homotopy_figure.m
% Path homotopy picture: why the winding number (1D) and the Chern number (2D) can only change
% when the bulk gap closes.
% Row a: SSH d(k) loop, trivial (winding 0). Shrinking w deforms it smoothly to a single point.
% Row b: SSH d(k) loop, topological (winding 1). Raising v slides it off the origin, but only by
%        passing THROUGH the origin, where d = 0, i.e. E = +-|d| = 0: the gap closes.
% Row c: QWZ, image of the Brillouin zone on the sphere, C = 0. Raising u shrinks the cap to the pole.
% Row d: QWZ, C = 1. The image covers the sphere; it can only be pulled off the south pole when
%        d = 0 somewhere (u = 2, at k = (pi, pi)): the gap closes, and afterwards C = 0.
% Winding and Chern numbers printed on each panel are computed, not typed in.
% Runs in MATLAB and GNU Octave (tested in Octave).
clear; close all;
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', 'common'));
cL = [0.12 0.20 0.45]; cG = [0.6 0.6 0.6]; cR = [0.80 0.10 0.10];
kk = linspace(0, 2*pi, 400);
f = figure('Position', [50 50 1700 1650], 'Color', 'w', 'Visible', 'off');
W = 0.20; H = 0.17; x0 = 0.06; dxp = 0.235; ys = [0.765 0.535 0.290 0.040];

%% rows a and b: SSH loops in the d_x, d_y plane (the plane with the origin removed)
rows = {struct('v', {1, 1, 1, 1}, 'w', {0.6, 0.4, 0.2, 0}), ...
        struct('v', {0.3, 0.7, 1.0, 1.4}, 'w', {1, 1, 1, 1})};
rt = {'(a) trivial loop (winding 0): lower w and it shrinks to a point, never touching the origin', ...
      '(b) topological loop (winding 1): to get it off the origin it must pass THROUGH it (gap closes)'};
for r = 1:2
  for p = 1:4
    v = rows{r}(p).v; w = rows{r}(p).w;
    ax = axes('Position', [x0 + (p-1)*dxp, ys(r), W, H]); hold on;
    plot([-1.6 2.6], [0 0], '-', 'Color', [0.85 0.85 0.85]); plot([0 0], [-1.3 1.3], '-', 'Color', [0.85 0.85 0.85]);
    dx = v + w*cos(kk); dy = w*sin(kk);
    closes = abs(v - w) < 1e-12;           % min |d| over k is |v - w|: the loop touches the origin
    if w > 0
      plot(dx, dy, '-', 'Color', cL, 'LineWidth', 2);
      for ka = [0.5 1.5]*pi           % arrowheads in the direction of increasing k
        i = find(kk >= ka, 1); t = [dx(i+2)-dx(i), dy(i+2)-dy(i)]; t = t/norm(t); n = [-t(2) t(1)];
        P = [dx(i) dy(i)] + [0.09*t; -0.06*t + 0.055*n; -0.06*t - 0.055*n];
        patch(P(:,1), P(:,2), cL, 'EdgeColor', cL);
      end
    else
      plot(v, 0, 'o', 'MarkerFaceColor', cL, 'MarkerEdgeColor', cL, 'MarkerSize', 7);
    end
    if closes
      plot(0, 0, 'o', 'MarkerSize', 16, 'Color', cR, 'LineWidth', 2.5);
      text(0.08, -0.28, 'gap closes (d = 0)', 'Color', cR, 'FontWeight', 'bold', 'FontSize', 10);
      lab = 'winding undefined';
    else
      plot(0, 0, 'ko', 'MarkerFaceColor', 'w', 'MarkerSize', 7, 'LineWidth', 1.5);   % the hole
      if w > 0
        ph = unwrap(atan2(dy, dx)); lab = sprintf('winding = %d', round((ph(end) - ph(1))/(2*pi)));
      else
        lab = 'winding = 0 (a point)';
      end
    end
    axis equal; axis([-1.3 2.5 -1.25 1.25]); set(gca, 'XTick', [], 'YTick', []); box on;
    title(sprintf('v = %g, w = %g:  %s', v, w, lab), 'FontSize', 11);
    if p == 1, ylabel('d_y'); end
    xlabel('d_x');
    if p < 4, annotation(f, 'arrow', [x0 + (p-1)*dxp + W + 0.004, x0 + p*dxp - 0.006], ys(r) + H/2*[1 1]); end
  end
  annotation(f, 'textbox', [0.02, ys(r) + H + 0.012, 0.96, 0.03], 'String', rt{r}, 'EdgeColor', 'none', ...
             'FontSize', 13, 'FontWeight', 'bold');
end

%% rows c and d: QWZ image of the Brillouin zone on the unit sphere
us = {[3 4 8 30], [1 1.7 2 2.5]};
rt = {'(c) C = 0: the image is a cap; raise u and it shrinks to the north pole (a point)', ...
      '(d) C = 1: the image covers the sphere; it only comes off the south pole when d = 0 (u = 2, gap closes)'};
kf = linspace(-pi, pi, 161); kl = linspace(-pi, pi, 25);
[Xs, Ys, Zs] = sphere(48);
for r = 1:2
  for p = 1:4
    u = us{r}(p);
    ax = axes('Position', [x0 + (p-1)*dxp, ys(r+2), W, H]); hold on;
    surf(Xs, Ys, Zs, 'FaceColor', [0.95 0.95 0.95], 'EdgeColor', 'none', 'FaceAlpha', 0.5);
    for a = kl(1:end-1)
      d = cat(3, sin(a)*ones(size(kf)), sin(kf), u + cos(a) + cos(kf));
      d = d./sqrt(sum(d.^2, 3));
      plot3(d(:,:,1), d(:,:,2), d(:,:,3), '-', 'Color', cL, 'LineWidth', 0.8);
    end
    plot3(0, 0, 1, 'k^', 'MarkerFaceColor', 'k', 'MarkerSize', 5);
    plot3(0, 0, -1, 'kv', 'MarkerFaceColor', 'k', 'MarkerSize', 5);
    if abs(u - 2) < 1e-12
      plot3(0, 0, -1, 'o', 'MarkerSize', 16, 'Color', cR, 'LineWidth', 2.5);
      text(0, 0, -1.45, 'gap closes: d = 0 at k = (\pi,\pi)', 'Color', cR, 'FontWeight', 'bold', 'FontSize', 10);
      lab = 'C undefined';
    else
      lab = sprintf('C = %d', qwz_chern(u, 40));
    end
    axis equal off; view(-30, 15); axis([-1.1 1.1 -1.1 1.1 -1.6 1.2]);
    annotation(f, 'textbox', [x0 + (p-1)*dxp, ys(r+2) - 0.025, W, 0.025], 'String', sprintf('u = %g:  %s', u, lab), ...
               'EdgeColor', 'none', 'HorizontalAlignment', 'center', 'FontSize', 11, 'FontWeight', 'bold');
    if p < 4, annotation(f, 'arrow', [x0 + (p-1)*dxp + W + 0.004, x0 + p*dxp - 0.006], ys(r+2) + H/2*[1 1]); end
  end
  annotation(f, 'textbox', [0.02, ys(r+2) + H + 0.012, 0.96, 0.03], 'String', rt{r}, 'EdgeColor', 'none', ...
             'FontSize', 13, 'FontWeight', 'bold');
end
print(f, fullfile(here, 'homotopy_paths.png'), '-dpng', '-r130'); close(f);
disp('homotopy figure written.');
