%% hole_coupling.m  --  cell-to-cell coupling across an air hole (back-of-envelope)
% A guided mode with effective index n_eff meets an air hole. In air (n_eff > 1) the field
% cannot propagate and decays as exp(-alpha*x), alpha = k0*sqrt(n_eff^2 - 1), k0 = 2*pi/lambda.
% Across a hole of diameter 2r the AMPLITUDE reaching the next cell is t = exp(-2*r*alpha).
% t is read as the coupling between neighbouring cells (the tunnelling that builds the bands,
% the gap and the Chern number), not as loss or noise.
% Limits: 1D planar decay through a slab, not a round hole with a Bloch mode; ignores leakage
% down into the YIG substrate. See README.md.
% Outputs (same folder): hole_coupling.png, hole_coupling_table_matlab.csv
% Runs in MATLAB and GNU Octave (tested in Octave 8).
clear; close all;
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end

%% ---------------- inputs ----------------
lambda      = 1550;               % nm, lasing wavelength for panel (a) and the table
lambda_cmp  = [1300 1550 1600];   % nm, comparison in panel (b)
r_nom       = 126.5;              % nm, ASSUMED hole radius (the paper does not give it)
period      = 1083.9/3;           % nm, outer-lattice period p/3 = 361.3; holes merge when 2r > period
n_list      = [1.5 2.0 2.08 2.5 3.0 3.5];
n_likely    = 2.08;               % inferred from the paper's ring mode spacing
target      = 0.01;               % coupling target for panel (b)
quantity    = 'amplitude';        % 'amplitude': t = |E2|/|E1|;  'intensity': t^2 = I2/I1
%% -----------------------------------------

if strcmp(quantity, 'amplitude'), pw = 1; qlabel = 'field amplitude ratio |E_2|/|E_1|';
else,                              pw = 2; qlabel = 'intensity ratio I_2/I_1'; end
alpha  = @(n, lam) 2*pi./lam .* sqrt(n.^2 - 1);
coup   = @(r, n, lam) exp(-2*pw*r.*alpha(n, lam));
r_targ = @(n, lam) -log(target) ./ (2*pw*alpha(n, lam));
r_merge = period/2;

%% ---------------- table ----------------
T = zeros(numel(n_list), 7);
for k = 1:numel(n_list)
  n = n_list(k); a = alpha(n, lambda); rt = r_targ(n, lambda);
  T(k, :) = [n, 1/a, exp(-2*r_nom*a), exp(-4*r_nom*a), rt, 2*rt, 2*rt/period];
end
fid = fopen(fullfile(here, 'hole_coupling_table_matlab.csv'), 'w');
fprintf(fid, 'n_eff,decay_length_nm,amplitude_coupling_at_nominal_r,intensity_coupling_at_nominal_r,r_for_%g_%s_nm,d_for_%g_%s_nm,d_over_period\n', target, quantity, target, quantity);
fprintf(fid, '%.4g,%.4g,%.4g,%.4g,%.4g,%.4g,%.4g\n', T.');
fclose(fid);
fprintf('wavelength %g nm, nominal r %g nm (ASSUMED), period %.1f nm\n', lambda, r_nom, period);
fprintf(' n_eff  decay(nm)  amp@r0  int@r0  r_target(nm)  d/period\n');
fprintf(' %5.2f  %8.1f  %6.3f  %6.4f  %10.1f  %7.2f\n', T(:, [1 2 3 4 5 7]).');
a_merge = -log(target)/(pw*period);                 % target reached exactly at d = period
n_need  = sqrt(1 + (a_merge*lambda/(2*pi))^2);
fprintf('target reachable without merging only if n_eff > %.2f (at %g nm)\n', n_need, lambda);

%% ---------------- figure ----------------
red = [0.75 0.15 0.10]; shade = [0.90 0.90 0.90];
greys = [0.75 0.60 0.45 0.30 0.15];
f = figure('Position', [50 50 1100 430], 'Color', 'w', 'Visible', 'off');

% (a) coupling vs radius
ax1 = axes('Position', [0.07 0.13 0.40 0.77]); hold on;
r = linspace(0, 400, 801);
if pw == 1, ylo = 1e-4; else, ylo = 1e-8; end
patch([r_merge r(end) r(end) r_merge], [ylo ylo 1.5 1.5], shade, 'EdgeColor', 'none');
h = []; lab = {}; g = 0;
for k = 1:numel(n_list)
  n = n_list(k); if n == n_likely, continue; end
  g = g + 1;
  h(end+1) = plot(r, coup(r, n, lambda), '-', 'Color', greys(g)*[1 1 1], 'LineWidth', 1.3);
  lab{end+1} = sprintf('n_{eff} = %g', n);
end
h(end+1) = plot(r, coup(r, n_likely, lambda), '-', 'Color', red, 'LineWidth', 2.2);
lab{end+1} = sprintf('n_{eff} = %g (likely)', n_likely);
plot([0 r(end)], target*[1 1], 'k--', 'LineWidth', 0.9);
text(395, target*1.5, sprintf('%g%% %s', 100*target, quantity), 'HorizontalAlignment', 'right', 'FontSize', 9);
plot(r_nom*[1 1], [ylo 1.5], 'k:', 'LineWidth', 1.0);
t0 = coup(r_nom, n_likely, lambda);
plot(r_nom, t0, 'o', 'Color', red, 'MarkerFaceColor', red, 'MarkerSize', 6);
text(r_nom + 8, 0.5, {sprintf('r = %g nm (assumed)', r_nom), sprintf('coupling %.2f', t0)}, 'FontSize', 9);
text(395, 0.7, {'holes merge', '(diameter > period)'}, 'HorizontalAlignment', 'right', 'FontSize', 9, 'Color', [0.35 0.35 0.35]);
set(ax1, 'YScale', 'log', 'XLim', [0 r(end)], 'YLim', [ylo 1.5], 'Box', 'on', 'TickDir', 'in', 'Layer', 'top');
xlabel('hole radius r (nm)'); ylabel(['coupling across hole (' qlabel ')']);
title(sprintf('(a) Cell-to-cell coupling at %g nm', lambda), 'FontWeight', 'normal');
legend(h, lab, 'Location', 'southwest', 'FontSize', 8); legend boxoff;

% (b) radius needed for the target vs n_eff
ax2 = axes('Position', [0.57 0.13 0.40 0.77]); hold on;
nn = linspace(1.05, 4.0, 600); ymax = 1000;
patch([1 4 4 1], [r_merge r_merge ymax ymax], shade, 'EdgeColor', 'none');
styles = {'--', '-', ':'}; hb = []; labb = {};
for k = 1:numel(lambda_cmp)
  hb(end+1) = plot(nn, r_targ(nn, lambda_cmp(k)), styles{k}, 'Color', 'k', 'LineWidth', 1.3);
  labb{end+1} = sprintf('%g nm', lambda_cmp(k));
end
plot([1 4], r_nom*[1 1], 'k:', 'LineWidth', 0.8);
text(1.05, r_nom - 40, sprintf('nominal r = %g nm (assumed)', r_nom), 'FontSize', 9);
plot(n_likely*[1 1], [0 ymax], '-', 'Color', red, 'LineWidth', 1.5);
rl = r_targ(n_likely, lambda);
plot(n_likely, rl, 'o', 'Color', red, 'MarkerFaceColor', red, 'MarkerSize', 6);
text(n_likely + 0.15, rl + 140, {sprintf('n_{eff} ~ %g: needs r = %.0f nm', n_likely, rl), ...
     sprintf('(diameter %.1f x period)', 2*rl/period)}, 'FontSize', 9, 'Color', red);
plot(n_need, r_merge, 'ks', 'MarkerFaceColor', 'k', 'MarkerSize', 5);
plot([n_need 3.45], [r_merge 95], 'k-', 'LineWidth', 0.6);
text(3.2, 55, {'reachable only for', sprintf('n_{eff} > %.1f', n_need)}, 'FontSize', 9);
text(3.95, 930, {'holes merge', sprintf('(r > period/2 = %.0f nm)', r_merge)}, 'HorizontalAlignment', 'right', 'FontSize', 9, 'Color', [0.35 0.35 0.35]);
set(ax2, 'XLim', [1 4], 'YLim', [0 ymax], 'Box', 'on', 'TickDir', 'in', 'Layer', 'top');
xlabel('effective index n_{eff}'); ylabel(sprintf('radius for %g%% %s coupling (nm)', 100*target, quantity));
title(sprintf('(b) Hole size needed to isolate cells to %g%%', 100*target), 'FontWeight', 'normal');
lg = legend(hb, labb, 'Location', 'east', 'FontSize', 8); legend boxoff;
title(lg, 'wavelength');

print(f, fullfile(here, 'hole_coupling.png'), '-dpng', '-r150'); close(f);
fprintf('saved %s\n', fullfile(here, 'hole_coupling.png'));
