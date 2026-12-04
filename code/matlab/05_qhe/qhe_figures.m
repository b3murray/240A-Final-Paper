%% qhe_figures.m
% Schematic integer quantum Hall figures (model curves, not measured data):
%  qhe_plateaus.png    : Hall resistance R_xy with plateaus at h/(nu e^2) and the longitudinal R_xx
%                        vanishing on each plateau, vs magnetic field at fixed carrier density
%                        (after von Klitzing, Dorda & Pepper, PRL 45, 494 (1980)).
%  qhe_edge_states.png : Landau levels E_n = hbar*wc*(n + 1/2) bending up at the sample edges
%                        (confining potential), the Fermi level crossing them gives one edge channel per
%                        filled level, moving in opposite directions on the two edges (Halperin 1982),
%                        plus a top view of a Hall bar with skipping orbits / chiral edge channels.
% Model: plateau steps are smoothed steps in the filling factor nu = n h/(e B) centred at half-integer
% filling (extended states at the Landau-level centres, localized states elsewhere); R_xx peaks are
% where the steps happen. Runs in MATLAB and GNU Octave (tested in Octave).
clear; close all;
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
h = 6.62607015e-34; e = 1.602176634e-19; RK = h/e^2;      % von Klitzing constant, 25812.807 ohm
n2d = 3e15;                                                % carrier density (m^-2), typical 2DEG
B = linspace(0.3, 14, 4000);
nu = n2d*h./(e*B);                                         % filling factor
w = 0.07;                                                  % width of the step (localization)
nmax = 30; nu_eff = zeros(size(B)); Rxx = zeros(size(B));
for k = 1:nmax
  s = 1./(1 + exp(-(nu - (k - 0.5))/w));                   % k-th Landau level fills around nu = k - 1/2
  nu_eff = nu_eff + s;
  Rxx = Rxx + exp(-((nu - (k - 0.5))/(1.6*w)).^2);
end
nu_eff = max(nu_eff, 0.02);
Rxy = RK./nu_eff;                                          % ohm
Rxx = Rxx .* B / max(B) * 0.35*RK;                         % schematic scale, grows with B like the data
Rcl = B/(n2d*e);                                           % classical Hall line
f = figure('Position', [50 50 1100 560], 'Color', 'w', 'Visible', 'off'); hold on;
plot(B, Rcl/1e3, '--', 'Color', [0.6 0.6 0.6], 'LineWidth', 1.2);
plot(B, Rxy/1e3, 'k-', 'LineWidth', 2.2);
plot(B, Rxx/1e3, '-', 'Color', [0.80 0.25 0.15], 'LineWidth', 1.6);
for v = 1:4
  Bv = n2d*h/(e*v);
  if Bv > B(1) && Bv < B(end)
    plot([0 B(end)], RK/v/1e3*[1 1], ':', 'Color', [0.3 0.3 0.8]);
    text(0.4, RK/v/1e3 + 0.5, sprintf('\\nu = %d:  h/%de^2 = %.3f k\\Omega', v, v, RK/v/1e3), 'Color', [0.2 0.2 0.7], 'FontSize', 9);
  end
end
xlabel('magnetic field B (T)'); ylabel('resistance (k\Omega)');
legend({'classical Hall line B/(ne)', 'R_{xy} (Hall)', 'R_{xx} (longitudinal, schematic scale)'}, 'Location', 'southeast');
title({'Integer quantum Hall effect (schematic model, n = 3\times10^{11} cm^{-2})', ...
       'Plateaus at R_{xy} = h/(\nu e^2) exactly where R_{xx} = 0'}, 'FontSize', 12);
xlim([0 B(end)]); ylim([0 30]); box on; grid on;
print(f, fullfile(here, 'qhe_plateaus.png'), '-dpng', '-r150'); close(f);

%% ---------- edge states ----------
f = figure('Position', [50 50 1500 560], 'Color', 'w', 'Visible', 'off');
ax = axes('Position', [0.06 0.13 0.42 0.74]); hold on;
X = linspace(-1.25, 1.25, 600);                 % guiding-centre position across the sample (width 2)
Vc = 6*max(abs(X) - 0.8, 0).^2*4;               % confining potential, flat in the bulk, rising at the edges
EF = 2.0;                                       % Fermi level (units of hbar*wc): between levels n=1 and n=2
cols = [0.15 0.35 0.75; 0.15 0.60 0.30; 0.75 0.40 0.10; 0.55 0.20 0.60];
for n = 0:3
  En = (n + 0.5) + Vc;
  occ = En <= EF;
  plot(X, En, '-', 'Color', [0.7 0.7 0.7], 'LineWidth', 1.2);
  Eo = En; Eo(~occ) = NaN;
  plot(X, Eo, '-', 'Color', cols(n+1, :), 'LineWidth', 2.5);
  text(-0.05, n + 0.5 + 0.13, sprintf('n = %d', n), 'Color', cols(n+1, :), 'FontWeight', 'bold');
  if n + 0.5 < EF
    xr = 0.8 + sqrt((EF - n - 0.5)/24);          % where E_n(X) = EF on the right edge
    plot([xr -xr], [EF EF], 'ko', 'MarkerFaceColor', 'y', 'MarkerSize', 8);
  end
end
plot(X, EF + 0*X, 'k--', 'LineWidth', 1.3); text(1.0, EF + 0.12, 'E_F', 'FontWeight', 'bold');
text(0.98, 0.45, {'this edge:', 'moves along +y'}, 'HorizontalAlignment', 'center', 'FontSize', 9);
text(-0.98, 0.45, {'this edge:', 'moves along -y'}, 'HorizontalAlignment', 'center', 'FontSize', 9);
xlabel('position across the sample, x'); ylabel('energy (ħω_c)');
title({'Landau levels E_n = ħω_c(n + 1/2) + V(x) bend up at the edges', ...
       'Each filled level crosses E_F once per edge (dots): 2 edge channels here, \nu = 2'}, 'FontSize', 11);
xlim([-1.25 1.25]); ylim([0 4.2]); box on;
% ---- Hall bar top view ----
ax = axes('Position', [0.55 0.10 0.42 0.78]); hold on;
Lb = 3; Wb = 1;
fill([-Lb Lb Lb -Lb], [-Wb -Wb Wb Wb], [0.93 0.95 1.0], 'EdgeColor', 'k', 'LineWidth', 1.5);
% bulk cyclotron orbits (closed, localized)
th = linspace(0, 2*pi, 60);
for xc = -2:1:2, for yc = [-0.35 0.35]
  plot(xc + 0.18*cos(th), yc + 0.18*sin(th), '-', 'Color', [0.5 0.5 0.5]);
end, end
% skipping orbits along top and bottom edges (opposite directions)
r = 0.2; tt = linspace(0, pi, 40);
for xc = -2.6:0.42:2.3
  plot(xc + r*cos(pi - tt), Wb - r*sin(tt), '-', 'Color', [0.8 0.2 0.1], 'LineWidth', 1.4);
  plot(-xc + r*cos(tt), -Wb + r*sin(tt), '-', 'Color', [0.1 0.3 0.8], 'LineWidth', 1.4);
end
arrow2(2.55, Wb - 0.08, 0.4, 0, [0.8 0.2 0.1]);
arrow2(-2.55, -Wb + 0.08, -0.4, 0, [0.1 0.3 0.8]);
text(0, Wb + 0.18, 'edge channel: moves right along the top edge', 'HorizontalAlignment', 'center', 'Color', [0.8 0.2 0.1]);
text(0, -Wb - 0.18, 'edge channel: moves left along the bottom edge', 'HorizontalAlignment', 'center', 'Color', [0.1 0.3 0.8]);
text(-Lb + 0.1, 0, 'B \otimes', 'FontSize', 14, 'FontWeight', 'bold');
text(0, 0, {'bulk: closed cyclotron orbits', '(localized, no net current)'}, 'HorizontalAlignment', 'center', 'FontSize', 9);
axis equal off; axis([-Lb-0.3 Lb+0.5 -Wb-0.4 Wb+0.4]);
title({'Top view of a Hall bar: chiral edge channels (semiclassical skipping orbits)', ...
       'direction set by the sign of B, so no backscattering within one edge'}, 'FontSize', 11);
print(f, fullfile(here, 'qhe_edge_states.png'), '-dpng', '-r150'); close(f);
disp('QHE figures written.');
