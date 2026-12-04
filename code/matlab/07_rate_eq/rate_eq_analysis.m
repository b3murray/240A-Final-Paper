%% rate_eq_analysis.m
% Linear-stability (eigen) analysis of the semiconductor laser rate equations, applied to
% Bahari et al., Nat. Phys. 17, 700 (2021), QH ring 2 (lambda = 1575 nm, 6 ns pump pulses at 290 kHz).
%   dN/dt = G_p - N/tau_n - v_g g(N) S
%   dS/dt = Gamma v_g g(N) S - S/tau_p + Gamma beta_sp N/tau_sp
% Parameters and their [paper]/[textbook]/[assumed]/[fit] tags are in re_params.m.
% Outputs (PNG + CSV + summary text) are written next to this script.
% Runs in MATLAB and GNU Octave (tested in Octave 8.4, about 1 min).
clear; close all;
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(here);
p = re_params();
k  = [0.35 0.35 0.35]; gr = [0.65 0.65 0.65]; lg = [0.88 0.88 0.88];   % greys
ac = [0.70 0.18 0.15];                                                  % single accent (red)
bl = [0.20 0.33 0.60];                                                  % second accent (blue)
fid = fopen(fullfile(here, 'rate_eq_summary.txt'), 'w');
say = @(varargin) fprintf(fid, varargin{:});
say('Rate-equation eigen-analysis, Bahari et al. 2021 (QH ring 2)\n\n');
say('CW threshold: N_th = %.3g cm^-3, G_th = %.3g cm^-3 s^-1, equivalent average pump %.3f uW/um^2 (paper: ~1)\n', p.Nth, p.Gth, p.rho_th_cw);
say('Photon lifetime tau_p = %.2f ps -> Q = %.0f, cold-cavity linewidth %.2f nm\n', p.tau_p*1e12, 2*pi*p.c/p.lam*p.tau_p, p.lam*1e7/(2*pi*p.c/p.lam*p.tau_p));
say('Modal loss 1/(v_g tau_p) = %.0f cm^-1, threshold material gain g_th = %.0f cm^-1\n\n', 1/(p.vg*p.tau_p), 1/(p.Gam*p.vg*p.tau_p));

%% ---------------- 1. steady state and eigen-analysis vs pump ----------------
x = unique([linspace(0.3, 0.95, 40), linspace(0.95, 1.1, 120), linspace(1.1, 3, 80)]);  % G/G_th
n = numel(x); lam = zeros(n, 2); K = zeros(n, 1); Krel = K; Kbal = K; sv = zeros(n, 2); svrel = sv;
Nss = zeros(n, 1); Sss = Nss;
for i = 1:n
  [Nss(i), Sss(i)] = re_steady(x(i)*p.Gth, p);
  J = re_jacobian(Nss(i), Sss(i), p);
  E = re_eig(J); lam(i, :) = E.lam.'; K(i) = E.K(1); sv(i, :) = E.sv.';
  D = diag([1/Nss(i), 1/Sss(i)]); Jr = D*J/D;          % relative deviations dN/N, dS/S
  Er = re_eig(Jr); Krel(i) = Er.K(1); svrel(i, :) = Er.sv.';
  c = sqrt(abs(Jr(2,1)/Jr(1,2))); Jb = diag([1 1/c])*Jr*diag([1 c]);  % balanced: |J12| = |J21|
  Eb = re_eig(Jb); Kbal(i) = Eb.K(1);
end
% exceptional point of the Jacobian: (tr J)^2 = 4 det J  -> eigenvalues and eigenvectors coalesce
discf = @(xx) re_eig(re_jacobian_at(xx, p)).disc;
xEP = fzero(discf, [1.0, 1.1]);
[NEP, SEP] = re_steady(xEP*p.Gth, p); EEP = re_eig(re_jacobian(NEP, SEP, p));
say('Exceptional point of the Jacobian (eigenvalues collide, relaxation oscillation starts): G/G_th = %.4f (%.3f uW/um^2), lambda = %.3g 1/s\n', xEP, xEP*p.rho_th_cw, real(EEP.lam(1)));
rho_paper_max = 1.1; xmax = rho_paper_max/p.rho_th_cw;
say('Paper''s highest pump 1.1 uW/um^2 = %.2f G_th at the pulse peak\n\n', xmax);
gam = -real(lam(:, 1)); fR = abs(imag(lam(:, 1)))/(2*pi);
say('  G/Gth   N/Nth     S(cm^-3)   lam1 (1/ns)          lam2 (1/ns)          fR(GHz)  1/gamma(ns)  K_raw     K_rel     K_bal   sv1/sv2\n');
for xi = [0.5 0.9 0.99 1.01 xEP 1.05 1.1 1.2 1.37 2 3]
  [~, i] = min(abs(x - xi));
  say('  %5.3f  %7.4f  %9.3g  %8.3f%+8.3fi  %8.3f%+8.3fi  %6.2f  %8.3f  %9.3g %9.3g %9.3g %9.3g\n', x(i), Nss(i)/p.Nth, Sss(i), ...
      real(lam(i,1))*1e-9, imag(lam(i,1))*1e-9, real(lam(i,2))*1e-9, imag(lam(i,2))*1e-9, fR(i)/1e9, 1/gam(i)*1e9, K(i), Krel(i), Kbal(i), sv(i,1)/sv(i,2));
end
T1 = [x(:), x(:)*p.rho_th_cw, Nss/p.Nth, Sss, real(lam), imag(lam), fR, gam, K, Krel, Kbal, sv];
fh = fopen(fullfile(here, 'eigen_vs_pump.csv'), 'w');
fprintf(fh, 'G_over_Gth,rho_avg_equiv,N_over_Nth,S_cm3,Re_lam1,Re_lam2,Im_lam1,Im_lam2,fR_Hz,gamma_1_per_s,K_raw,K_rel,K_bal,sv1,sv2\n');
fprintf(fh, [repmat('%.6g,', 1, 14) '%.6g\n'], T1.'); fclose(fh);

% transient amplification in relative coordinates at 1.2 G_th: max_t ||exp(J t)||
[N12, S12] = re_steady(1.2*p.Gth, p); J12 = re_jacobian(N12, S12, p); D = diag([1/N12, 1/S12]); Jr = D*J12/D;
tt = linspace(0, 3e-9, 3000); gmax = 0; for j = 1:numel(tt), gmax = max(gmax, norm(expm(Jr*tt(j)))); end
kick = zeros(1, numel(tt)); for j = 1:numel(tt), z = expm(Jr*tt(j))*[0.01; 0]; kick(j) = abs(z(2)); end
say('\nAt 1.2 G_th, relative coordinates: max_t ||exp(Jt)|| = %.1f; a 1%% carrier kick gives a peak photon deviation of %.1f%%\n', gmax, 100*max(kick));
say('Below threshold the two eigenvalues are real: carrier mode ~ -1/tau_n and photon (cavity) mode = -(1/tau_p - Gamma vg g).\n\n');

%% ---------------- 2. pulsed time-domain runs over the paper's pump range ----------------
rho = linspace(0.60, 1.15, 23); tgrid = linspace(-15e-9, 15e-9, 3001);
ES = zeros(size(rho)); EN = ES; FW = ES; ovs = ES; tdel = ES; fq = ES;
for i = 1:numel(rho)
  [t, N, S] = re_pulse(rho(i), p, tgrid);
  ES(i) = trapz(t, S); EN(i) = trapz(t, N); FW(i) = re_acfwhm(t, S + p.kappa*N);
  ovs(i) = max(N)/p.Nth;
  [~, im] = max(S); tdel(i) = t(im);
  % quasi-steady check: adiabatic S for the instantaneous pump, on a coarse grid
  ii = 1:10:numel(t); Sad = zeros(size(ii));
  for j = 1:numel(ii), [~, Sad(j)] = re_steady(max(re_rho2G(rho(i), p)*exp(-4*log(2)*t(ii(j))^2/p.T^2), 1e20), p); end
  Sc = S(ii); ok = abs(Sc(:) - Sad(:)) ./ Sad(:) < 0.10;
  fq(i) = sum(Sc(ok))/sum(Sc);
end
Edet = ES + p.kappa*EN;
LL = csvread(fullfile(here, 'paper_fig3d_LL.csv'), 1, 0); FWp = csvread(fullfile(here, 'paper_fig3f_fwhm.csv'), 1, 0);
A = exp(mean(log(LL(:,2)) - log(interp1(rho, Edet, LL(:,1)))));
say('Pulsed runs (Gaussian 6 ns pump):\n  rho   peakN/Nth  photons emitted within 10%% of adiabatic steady state   g2-FWHM model (ns)   S peak time after pump peak (ns)\n');
for i = 1:2:numel(rho), say('  %.3f   %.4f        %5.1f %%                                          %5.2f              %5.2f\n', rho(i), ovs(i), 100*fq(i), FW(i)*1e9, tdel(i)*1e9); end
fh = fopen(fullfile(here, 'pulsed_vs_pump.csv'), 'w');
fprintf(fh, 'rho_avg,E_S,E_N,E_detected_scaled,g2_FWHM_ns,peakN_over_Nth,frac_quasi_steady,t_peak_ns\n');
fprintf(fh, '%.4f,%.5g,%.5g,%.5g,%.4f,%.5f,%.4f,%.4f\n', [rho; ES; EN; A*Edet; FW*1e9; ovs; fq; tdel*1e9]); fclose(fh);
fclose(fid);

%% ---------------- Figure (a): root locus ----------------
f = figure('Position', [50 50 1250 500], 'Color', 'w', 'Visible', 'off');
subplot(1, 2, 1); hold on;
inr = x <= xmax; 
for b = 1:2
  plot(real(lam(:, b))*1e-9, imag(lam(:, b))*1e-9, '-', 'Color', gr, 'LineWidth', 1.2);
  plot(real(lam(inr, b))*1e-9, imag(lam(inr, b))*1e-9, '-', 'Color', 'k', 'LineWidth', 2.2);
end
plot(real(EEP.lam(1))*1e-9, 0, 'o', 'Color', ac, 'MarkerSize', 9, 'LineWidth', 2);
text(real(EEP.lam(1))*1e-9 - 30, -22, sprintf('exceptional point\nG = %.3f G_{th}', xEP), 'Color', ac, 'FontSize', 9);
for xm = [0.99 1.01 1.1 1.37 2 3]
  [~, i] = min(abs(x - xm));
  plot(real(lam(i, :))*1e-9, imag(lam(i, :))*1e-9, 'k.', 'MarkerSize', 14);
  if imag(lam(i,1)) > 0, text(real(lam(i,1))*1e-9 + 0.8, imag(lam(i,1))*1e-9, sprintf('%.3g G_{th}', xm), 'FontSize', 8);
  else, text(real(lam(i,2))*1e-9, 5, sprintf('%.3g', xm), 'FontSize', 8, 'HorizontalAlignment', 'center'); end
end
text(-2, -6, 'carrier: -1/\tau_n', 'FontSize', 8, 'HorizontalAlignment', 'right');
text(-45, 5, 'photon (cavity) eigenvalue  \rightarrow', 'FontSize', 8);
plot([-80 5], [0 0], ':', 'Color', gr); plot([0 0], [-90 90], ':', 'Color', gr);
xlim([-75 3]); ylim([-90 90]); box on;
xlabel('Re \lambda  (1/ns)   decay rate'); ylabel('Im \lambda  (rad/ns)   oscillation');
title({'(a) Jacobian eigenvalues as the pump rises (root locus)', 'black: pump range in Fig. 3d (up to 1.1 \muW/\mum^2)'}, 'FontSize', 11);
text(-74, 80, sprintf('below threshold the photon eigenvalue\nstarts far left (-%.0f /ns at 0.5 G_{th})', -real(lam(find(x>=0.5,1),2))*1e-9), 'FontSize', 8, 'Color', k);
subplot(1, 2, 2);
semilogy(x, -real(lam(:,1))*1e-9, 'k-', 'LineWidth', 1.8); hold on;
semilogy(x, -real(lam(:,2))*1e-9, '--', 'Color', k, 'LineWidth', 1.4);
semilogy(x, abs(imag(lam(:,1)))*1e-9, '-', 'Color', bl, 'LineWidth', 1.8);
plot([xEP xEP], [1e-1 1e4], '-', 'Color', ac); plot([xmax xmax], [1e-1 1e4], ':', 'Color', k);
text(xEP + 0.03, 3e3, 'EP', 'Color', ac); text(xmax + 0.03, 3e3, '1.1 \muW/\mum^2', 'FontSize', 8);
xlabel('pump G / G_{th}'); ylabel('rate (1/ns)'); xlim([0.3 3]); ylim([0.3 5e3]);
legend({'-Re \lambda_1 (slow)', '-Re \lambda_2 (fast)', '|Im \lambda|'}, 'Location', 'northeast');
title({'(b) the photon (cavity) eigenvalue slows down toward threshold,', 'collides with the carrier one, and they become an oscillating pair'}, 'FontSize', 11); grid on;
print(f, fullfile(here, 're_root_locus.png'), '-dpng', '-r150'); close(f);

%% ---------------- Figure (b): phase portraits ----------------
f = figure('Position', [50 50 1250 560], 'Color', 'w', 'Visible', 'off');
cases = [0.90, 1.20]; ttl = {'below threshold, G = 0.90 G_{th}: stable node', 'above threshold, G = 1.20 G_{th}: stable focus (spiral)'};
for cc = 1:2
  G = cases(cc)*p.Gth; [Ns, Ss] = re_steady(G, p); J = re_jacobian(Ns, Ss, p);
  D = diag([1/Ns, 1/Ss]); Jr = D*J/D; cfac = sqrt(abs(Jr(2,1)/Jr(1,2)));
  B = diag([1, 1/cfac]);                  % plot coordinates: u = dN/N*,  v = (dS/S*)/cfac
  Eb = re_eig(B*Jr/B);
  subplot(1, 2, cc); hold on;
  r0 = 0.6*[1 1]; if cc == 1, r0 = [0.08 0.08]; else r0 = [0.006 0.006]; end
  ang = linspace(0, 2*pi, 13); ang(end) = [];
  opt = odeset('RelTol', 1e-8, 'AbsTol', [1e6 1e-3], 'MaxStep', 2e-12, 'InitialStep', 1e-15);
  for a = ang
    u0 = r0(1)*cos(a); v0 = r0(2)*sin(a);
    y0 = [Ns*(1 + u0); Ss*(1 + v0*cfac)];
    if y0(2) <= 0, continue; end
    [~, y] = ode15s(@(tt, yy) re_rhs(tt, yy, p, -G), linspace(0, 6e-9, 4000), y0, opt);
    u = y(:,1)/Ns - 1; v = (y(:,2)/Ss - 1)/cfac;
    plot(u, v, '-', 'Color', gr, 'LineWidth', 0.9); plot(u(1), v(1), '.', 'Color', k, 'MarkerSize', 10);
  end
  L = 0.9*r0(1);
  if isreal(Eb.lam)
    for i = 1:2
      vv = Eb.V(:, i)/norm(Eb.V(:, i))*L; ww = Eb.W(i, :).'/norm(Eb.W(i, :))*L*0.8;
      plot([-vv(1) vv(1)], [-vv(2) vv(2)], '-', 'Color', 'k', 'LineWidth', 2.2 - 0.8*(i-1));
      plot([-ww(1) ww(1)], [-ww(2) ww(2)], '--', 'Color', ac, 'LineWidth', 1.5 - 0.5*(i-1));
      text(vv(1)*0.75 + 0.004, vv(2)*0.75 + 0.006, sprintf('v_%d  (\\lambda_%d = %.3g /ns)', i, i, real(Eb.lam(i))*1e-9), 'FontSize', 9);
      text(-ww(1)*0.9 + 0.004, -ww(2)*0.9 - 0.006, sprintf('w_%d', i), 'FontSize', 9, 'Color', ac);
    end
    note = sprintf('fast photon decay (vertical), then slow carrier decay; K = %.2f, so left \\approx right', Eb.K(1));
  else
    v1 = Eb.V(:, 1); v1 = v1/max(abs(v1))*L; w1 = Eb.W(1, :).'; w1 = w1/norm(w1)*L*0.8;
    re_arrow([0 0], real(v1).', 'k', 2.2); re_arrow([0 0], imag(v1).', k, 1.4);
    re_arrow([0 0], real(w1).', ac, 1.5, '--'); re_arrow([0 0], imag(w1).', ac, 1.0, '--');
    text(real(v1(1)), real(v1(2)), ' Re v', 'FontSize', 9); text(imag(v1(1)), imag(v1(2)), ' Im v', 'FontSize', 9, 'Color', k);
    text(real(w1(1)), real(w1(2)), ' Re w', 'FontSize', 9, 'Color', ac); text(imag(w1(1)), imag(w1(2)), ' Im w', 'FontSize', 9, 'Color', ac);
    note = sprintf('\\lambda = %.2f \\pm %.1fi /ns: f_R = %.1f GHz, 1/\\gamma = %.2f ns, K = %.2f', real(Eb.lam(1))*1e-9, abs(imag(Eb.lam(1)))*1e-9, abs(imag(Eb.lam(1)))/2/pi*1e-9, -1/real(Eb.lam(1))*1e9, Eb.K(1));
  end
  plot(0, 0, 'o', 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'k', 'MarkerSize', 6);
  axis equal; xlim(1.25*r0(1)*[-1 1]); ylim(1.25*r0(2)*[-1 1]); box on;
  xlabel('\deltaN / N^*'); ylabel(sprintf('(\\deltaS / S^*) / c,   c = %.0f', cfac));
  title({ttl{cc}, note}, 'FontSize', 10);
end
annotation('textbox', [0.05 0.0 0.9 0.07], 'String', ...
  {'Grey: nonlinear trajectories (6 ns, constant pump). Black: right eigenvectors. Red dashed: left eigenvectors (W V = I).', 'Photon axis divided by c so the off-diagonal Jacobian entries are equal in size; in these units J is nearly normal.'}, ...
  'EdgeColor', 'none', 'FontSize', 9, 'HorizontalAlignment', 'center');
print(f, fullfile(here, 're_phase_portrait.png'), '-dpng', '-r150'); close(f);

%% ---------------- Figure (c): relaxation frequency, damping, time scales ----------------
f = figure('Position', [50 50 1250 500], 'Color', 'w', 'Visible', 'off');
rx = x*p.rho_th_cw; osc = imag(lam(:,1)) ~= 0;
subplot(1, 2, 1); hold on;
patch([0.65 1.1 1.1 0.65], [0 0 20 20], lg, 'EdgeColor', 'none');
plot(rx(osc), fR(osc)/1e9, 'k-', 'LineWidth', 2); plot(rx, gam/1e9/(2*pi), '--', 'Color', ac, 'LineWidth', 1.8);
plot(xEP*p.rho_th_cw*[1 1], [0 20], '-', 'Color', ac);
xlabel('equivalent average pump (\muW/\mum^2)  [CW at the pulse peak]'); ylabel('GHz');
legend({'paper''s pump range', 'relaxation frequency f_R', 'damping \gamma/2\pi'}, 'Location', 'northwest');
xlim([0.6 2.4]); ylim([0 12]); box on; grid on;
title({'(c) relaxation oscillation', sprintf('CW threshold %.2f, EP at %.3f \\muW/\\mum^2', p.rho_th_cw, xEP*p.rho_th_cw)}, 'FontSize', 11);
subplot(1, 2, 2);
semilogy(rx, 1./gam*1e9, 'k-', 'LineWidth', 2); hold on;
semilogy(rx(osc), 1./fR(osc)*1e9, '-', 'Color', bl, 'LineWidth', 1.6);
semilogy([0.6 2.4], [6 6], '-', 'Color', ac, 'LineWidth', 1.5); text(1.7, 7.3, 'pump pulse 6 ns', 'Color', ac);
trise = p.T/sqrt(4*log(2))*(sqrt(log(10)) - sqrt(log(10/9)));
semilogy([0.6 2.4], trise*1e9*[1 1], ':', 'Color', ac, 'LineWidth', 1.5); text(1.7, trise*1e9*1.2, 'pump 10-90% rise', 'Color', ac);
semilogy(xEP*p.rho_th_cw*[1 1], [0.01 100], '-', 'Color', ac);
xlabel('equivalent average pump (\muW/\mum^2)'); ylabel('time (ns)'); xlim([0.6 2.4]); ylim([0.05 30]); grid on;
legend({'decay time 1/\gamma (slowest eigenvalue)', 'relaxation period 1/f_R'}, 'Location', 'southeast');
title({'(d) time scales vs the 6 ns pulse', 'decay time stays below 1 ns except right at threshold'}, 'FontSize', 11);
print(f, fullfile(here, 're_relaxation_vs_pump.png'), '-dpng', '-r150'); close(f);

%% ---------------- Figure: non-normality (Petermann-like factor, SVD) ----------------
f = figure('Position', [50 50 1250 460], 'Color', 'w', 'Visible', 'off');
subplot(1, 2, 1);
semilogy(x, K, 'k-', 'LineWidth', 1.8); hold on; semilogy(x, Krel, '--', 'Color', k, 'LineWidth', 1.5);
semilogy(x, Kbal, '-', 'Color', bl, 'LineWidth', 1.5); semilogy([xEP xEP], [1 1e8], '-', 'Color', ac);
xlabel('pump G / G_{th}'); ylabel('K = |w|^2|v|^2 / |w\cdotv|^2'); xlim([0.3 3]); ylim([1 1e8]); grid on;
legend({'raw (N, S) in cm^{-3}', 'relative (\deltaN/N, \deltaS/S)', 'balanced (|J_{12}| = |J_{21}|)'}, 'Location', 'northeast');
title({'(e) Petermann-like non-normality factor', 'depends on units, but diverges at the EP in every choice'}, 'FontSize', 11);
subplot(1, 2, 2);
semilogy(x, sv(:,1)*1e-9, 'k-', 'LineWidth', 1.8); hold on; semilogy(x, sv(:,2)*1e-9, '--', 'Color', k, 'LineWidth', 1.5);
semilogy(x, abs(lam(:,1))*1e-9, '-', 'Color', bl, 'LineWidth', 1.2); semilogy(x, abs(lam(:,2))*1e-9, '--', 'Color', bl, 'LineWidth', 1.2);
semilogy([xEP xEP], [1e-3 1e5], '-', 'Color', ac);
xlabel('pump G / G_{th}'); ylabel('1/ns'); xlim([0.3 3]); grid on;
legend({'\sigma_1 (raw)', '\sigma_2 (raw)', '|\lambda_1|', '|\lambda_2|'}, 'Location', 'east');
title({'(f) singular values vs |eigenvalues|', '\sigma_1 \approx 1/(\Gamma\tau_p): photons deplete carriers fast; \sigma_1\sigma_2 = |\lambda_1\lambda_2|'}, 'FontSize', 11);
print(f, fullfile(here, 're_nonnormality.png'), '-dpng', '-r150'); close(f);

%% ---------------- Figure: 6 ns pulse in time ----------------
f = figure('Position', [50 50 1100 700], 'Color', 'w', 'Visible', 'off');
rr = [0.80 0.90 1.00 1.10]; sty = {':', '-.', '--', '-'};
ax1 = subplot(2, 1, 1); hold on; ax2 = subplot(2, 1, 2); hold on;
tp = linspace(-15, 15, 600); pmp = exp(-4*log(2)*tp.^2/6^2);
axes(ax1); fill([tp fliplr(tp)], [0.0 + 0.3*pmp, zeros(size(tp))], lg, 'EdgeColor', 'none');
for i = 1:numel(rr)
  [t, N, S] = re_pulse(rr(i), p, tgrid);
  axes(ax1); plot(t*1e9, N/p.Nth, sty{i}, 'Color', 'k', 'LineWidth', 1.5);
  axes(ax2); semilogy(t*1e9, S, sty{i}, 'Color', 'k', 'LineWidth', 1.5);
end
axes(ax1); plot([-15 15], [1 1], '-', 'Color', ac); text(-11.5, 1.04, 'N_{th} (gain clamped)', 'Color', ac);
ylabel('N / N_{th}'); xlim([-12 12]); ylim([0 1.12]); box on;
legend({'pump pulse (shape)', '0.80 \muW/\mum^2', '0.90', '1.00', '1.10'}, 'Location', 'northeast');
title({'6 ns Gaussian pump: carriers rise and clamp at N_{th} (overshoot < 1%)', 'photons: turn-on spike and about 1 ns of relaxation ringing, then they follow the pump'}, 'FontSize', 11);
axes(ax2); set(ax2, 'YScale', 'log'); xlabel('time (ns), pump peak at 0'); ylabel('S (photons/cm^3)'); xlim([-12 12]); ylim([1e9 1e15]); box on; grid on;
print(f, fullfile(here, 're_pulse_time_domain.png'), '-dpng', '-r150'); close(f);

%% ---------------- Figure: model vs paper Fig. 3d,f ----------------
f = figure('Position', [50 50 1250 480], 'Color', 'w', 'Visible', 'off');
subplot(1, 2, 1);
semilogy(LL(:,1), LL(:,2), 'o', 'Color', 'k', 'MarkerFaceColor', lg, 'MarkerSize', 6); hold on;
semilogy(rho, A*Edet, '-', 'Color', ac, 'LineWidth', 2);
semilogy(rho, A*ES, '--', 'Color', k, 'LineWidth', 1.2);
plot(p.rho_th_cw*[1 1], [0.05 50], ':', 'Color', k); text(p.rho_th_cw - 0.005, 25, 'CW threshold', 'HorizontalAlignment', 'right', 'FontSize', 9);
plot([1 1], [0.05 50], ':', 'Color', ac); text(1.005, 25, 'paper: ~1', 'Color', ac, 'FontSize', 9);
xlabel('average pump density \rho (\muW/\mum^2)'); ylabel('output per pulse (a.u.)'); xlim([0.6 1.15]); ylim([0.05 50]); grid on;
legend({'paper Fig. 3d (digitized)', 'model: lasing mode + PL background', 'model: lasing mode only'}, 'Location', 'southeast');
title({'(g) light-light curve, pulsed rate-equation fit', sprintf('fit: \\tau_p = %.2f ps (Q \\approx %.0f), \\beta_{sp} = %.1e', p.tau_p*1e12, 2*pi*p.c/p.lam*p.tau_p, p.beta)}, 'FontSize', 11);
subplot(1, 2, 2);
plot(FWp(:,1), FWp(:,2), 'o', 'Color', 'k', 'MarkerFaceColor', lg, 'MarkerSize', 6); hold on;
plot(rho, FW*1e9, '-', 'Color', ac, 'LineWidth', 2);
xlabel('average pump density \rho (\muW/\mum^2)'); ylabel('g^{(2)}(\tau) pulse FWHM (ns)'); xlim([0.6 1.15]); ylim([0 9]); grid on;
legend({'paper Fig. 3f (digitized)', 'model: autocorrelation of output pulse (no detector response)'}, 'Location', 'southwest');
title({'(h) width of the g^{(2)} pulse: prediction, not fitted', 'same dip-then-rise; model sits lower and dips earlier'}, 'FontSize', 11);
print(f, fullfile(here, 're_LL_vs_paper.png'), '-dpng', '-r150'); close(f);
disp('done');
