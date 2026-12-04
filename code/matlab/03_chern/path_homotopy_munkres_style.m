%% path_homotopy_munkres_style.m
% Original black-and-white schematic of a path homotopy, drawn in the style of
% textbook topology figures (concept: Munkres, Topology, 2nd ed., Sec. 51).
% (a) Two paths f and g from x0 to x1 (endpoints fixed) and the intermediate
%     paths F(s,t) that sweep from f (t = 0) to g (t = 1).
% (b) The same plane with a puncture: f and g pass on opposite sides of the hole,
%     so the sweep from f gets stuck at the hole and f, g are NOT path homotopic.
% (c) Loops in the punctured plane: a loop around the hole cannot be shrunk to a
%     point (winding 1, like the SSH loop around q = 0); a loop beside it can.
% Output: path_homotopy_munkres_style.png next to this file.
% Runs in MATLAB and GNU Octave (tested in Octave). No local functions (Octave).
clear; close all;
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end

fig = figure('Color', 'w', 'Position', [50 50 1500 420]);
lw = 1.6; fs = 15; grey = [0.55 0.55 0.55];
s = linspace(0, 1, 200);
x0 = [0 0]; x1 = [4 0];
% arrowhead: small filled triangle at point p pointing along direction d
ah = @(p, d, sc) patch(p(1) + sc*[0, -1, -1]*d(1) - sc*[0, 0.45, -0.45]*d(2), ...
                       p(2) + sc*[0, -1, -1]*d(2) + sc*[0, 0.45, -0.45]*d(1), 'k', 'EdgeColor', 'k');

%% (a) path homotopy
ax1 = subplot(1, 3, 1); hold on; axis equal off;
fy = -1.3*sin(pi*s) + 0.25*sin(2*pi*s);       % f: below
gy =  1.4*sin(pi*s) + 0.30*sin(3*pi*s);       % g: above
px = 4*s;
% the space X: a rounded outline
th = linspace(0, 2*pi, 300);
plot(2 + 2.9*cos(th), 0.1 + 2.3*sin(th), 'Color', grey, 'LineWidth', 1);
text(4.1, 2.2, 'X', 'FontSize', fs, 'FontAngle', 'italic');
for t = [0.25 0.5 0.75]
  plot(px, (1-t)*fy + t*gy, '--', 'Color', [0.35 0.35 0.35], 'LineWidth', 1);
end
plot(px, fy, 'k', 'LineWidth', lw); plot(px, gy, 'k', 'LineWidth', lw);
i = 110; d = [px(i+1)-px(i), fy(i+1)-fy(i)]; ah([px(i) fy(i)], d/norm(d), 0.22);
d = [px(i+1)-px(i), gy(i+1)-gy(i)]; ah([px(i) gy(i)], d/norm(d), 0.22);
plot(x0(1), x0(2), 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 7);
plot(x1(1), x1(2), 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 7);
text(-0.55, 0, 'x_0', 'FontSize', fs); text(4.15, 0, 'x_1', 'FontSize', fs);
text(2.0, -1.75, 'f = F(s,0)', 'FontSize', fs-2, 'HorizontalAlignment', 'center');
text(2.0, 1.75, 'g = F(s,1)', 'FontSize', fs-2, 'HorizontalAlignment', 'center');
text(1.25, 0.32, 'F(s,t)', 'FontSize', fs-3, 'Color', [0.3 0.3 0.3]);
% t arrow
plot([3.35 3.35], [-0.5 0.5], 'k', 'LineWidth', 1); ah([3.35 0.55], [0 1], 0.15);
text(3.45, 0.3, 't', 'FontSize', fs-2, 'FontAngle', 'italic');
title('(a) f and g path homotopic: endpoints fixed for every t', 'FontSize', fs-2, 'FontWeight', 'normal');
xlim([-1 5]); ylim([-2.4 2.6]);

%% (b) puncture between f and g
ax2 = subplot(1, 3, 2); hold on; axis equal off;
plot(2 + 2.9*cos(th), 0.1 + 2.3*sin(th), 'Color', grey, 'LineWidth', 1);
text(4.3, 2.0, 'X \\ \{p\}', 'FontSize', fs-2, 'FontAngle', 'italic');
hc = [2 0.1]; hr = 0.22;
fill(hc(1) + hr*cos(th), hc(2) + hr*sin(th), 'w', 'EdgeColor', 'k', 'LineWidth', lw);
text(hc(1) + 0.3, hc(2) - 0.02, 'p', 'FontSize', fs, 'FontAngle', 'italic');
% sweep from f stops below the hole
for t = [0.3 0.55 0.75]
  yy = (1-t)*fy;  % pull f up toward the straight line, which hits the hole
  plot(px, yy, '--', 'Color', [0.35 0.35 0.35], 'LineWidth', 1);
end
plot(px, fy, 'k', 'LineWidth', lw); plot(px, gy, 'k', 'LineWidth', lw);
d = [px(i+1)-px(i), fy(i+1)-fy(i)]; ah([px(i) fy(i)], d/norm(d), 0.22);
d = [px(i+1)-px(i), gy(i+1)-gy(i)]; ah([px(i) gy(i)], d/norm(d), 0.22);
plot(x0(1), x0(2), 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 7);
plot(x1(1), x1(2), 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 7);
text(-0.55, 0, 'x_0', 'FontSize', fs); text(4.15, 0, 'x_1', 'FontSize', fs);
text(2.0, -1.55, 'f', 'FontSize', fs, 'FontAngle', 'italic', 'HorizontalAlignment', 'center');
text(2.0, 1.75, 'g', 'FontSize', fs, 'FontAngle', 'italic', 'HorizontalAlignment', 'center');
text(2.0, 0.6, 'stuck at p', 'FontSize', fs-4, 'HorizontalAlignment', 'center', 'Color', [0.3 0.3 0.3]);
title('(b) puncture between f and g: not path homotopic', 'FontSize', fs-2, 'FontWeight', 'normal');
xlim([-1 5]); ylim([-2.4 2.6]);

%% (c) loops in the punctured plane
ax3 = subplot(1, 3, 3); hold on; axis equal off;
plot(2 + 2.9*cos(th), 0.1 + 2.3*sin(th), 'Color', grey, 'LineWidth', 1);
fill(hc(1) + hr*cos(th), hc(2) + hr*sin(th), 'w', 'EdgeColor', 'k', 'LineWidth', lw);
text(hc(1) + 0.28, hc(2) - 0.05, 'p', 'FontSize', fs, 'FontAngle', 'italic');
% loop around the hole, with shrinking copies that stop at the hole
for r = [1.0 0.72 0.46]
  ls = '--'; c = [0.35 0.35 0.35]; if r == 1.0, ls = '-'; c = 'k'; end
  plot(hc(1) + r*cos(th), hc(2) + 0.85*r*sin(th), ls, 'Color', c, 'LineWidth', lw - 0.6*(r < 0.9));
end
ah([hc(1) hc(2) + 0.85*1.0], [-1 0], 0.2);
text(hc(1), hc(2) - 1.25, '\gamma_1: winds once around p', 'FontSize', fs-3, 'HorizontalAlignment', 'center');
% contractible loop beside the hole, shrinking to a point
lc = [3.75 1.1];
for r = [0.45 0.28 0.12]
  ls = '--'; c = [0.35 0.35 0.35]; if r == 0.45, ls = '-'; c = 'k'; end
  plot(lc(1) + r*cos(th), lc(2) + r*sin(th), ls, 'Color', c, 'LineWidth', 1.2);
end
plot(lc(1), lc(2), 'k.', 'MarkerSize', 12);
ah([lc(1) lc(2) + 0.45], [-1 0], 0.15);
text(lc(1), lc(2) + 0.7, '\gamma_2 shrinks to a point', 'FontSize', fs-3, 'HorizontalAlignment', 'center');
title('(c) loops: \gamma_1 cannot shrink past p, \gamma_2 can', 'FontSize', fs-2, 'FontWeight', 'normal');
xlim([-1 5]); ylim([-2.4 2.6]);

set([ax1 ax2 ax3], 'Clipping', 'off');
out = fullfile(here, 'path_homotopy_munkres_style.png');
print(fig, out, '-dpng', '-r200');
fprintf('wrote %s\n', out);
