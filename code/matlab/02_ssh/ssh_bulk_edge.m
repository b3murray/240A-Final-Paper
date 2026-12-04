%% ssh_bulk_edge.m
% SSH bulk and edge in one figure, trivial (v = 1, w = 0.5) vs topological (v = 0.5, w = 1).
% Left: a finite open chain (10 cells). Each site is drawn as a circle whose AREA is |psi|^2 of the
%       state closest to E = 0 (in the topological case: the left and right zero modes, rotated so
%       each sits on one end). Bonds drawn with thickness ~ hopping.
% Right: bulk bands E(k) = +-|v + w e^{ik}| of the infinite chain, with the energies of the open
%       chain (40 cells) as ticks on the right edge: the two zero modes sit in the middle of the gap
%       only in the topological case.
% Runs in MATLAB and GNU Octave (tested in Octave).
clear; close all;
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
cA = [0.85 0.20 0.15]; cB = [0.15 0.35 0.80]; cv = [0.25 0.25 0.25]; cw = [0.95 0.55 0.10];
cases = {1.0, 0.5, 'trivial (v = 1, w = 0.5), winding 0'; 0.5, 1.0, 'topological (v = 0.5, w = 1), winding 1'};
f = figure('Position', [50 50 1700 760], 'Color', 'w', 'Visible', 'off');
for r = 1:2
  v = cases{r,1}; w = cases{r,2};
  % ---- open chain, N cells ----
  N = 10; Hc = zeros(2*N);
  for m = 1:N
    Hc(2*m, 2*m-1) = v; if m < N, Hc(2*m+1, 2*m) = w; end
  end
  Hc = Hc + Hc'; [V, D] = eig(Hc); E = diag(D);
  [~, o] = sort(abs(E)); z = o(1:2);                      % the two states closest to E = 0
  if all(abs(E(z)) < 1e-2)                                 % zero modes: rotate into left / right edge states
    Vz = V(:, z);
    psiL = Vz*(Vz(1, :)'); psiL = psiL/norm(psiL);
    psiR = Vz*(Vz(end, :)'); psiR = psiR/norm(psiR);
    states = {psiL, psiR}; lab = sprintf('the two E = 0 states (|E| < 10^{-%d}): one on each end', floor(-log10(max(abs(E(z)))+1e-16)));
  else
    states = {V(:, z(1))}; lab = sprintf('state closest to E = 0 (E = %.2f, in a band): spread over the chain', abs(E(z(1))));
  end
  ax = axes('Position', [0.03, 0.56 - (r-1)*0.48, 0.56, 0.32]); hold on;
  xs = zeros(1, 2*N); xs(1:2:end) = (0:N-1); xs(2:2:end) = (0:N-1) + 0.42;
  for m = 1:N, plot(xs([2*m-1 2*m]), [0 0], '-', 'Color', cv, 'LineWidth', 1 + 4*v); end
  for m = 1:N-1, plot(xs([2*m 2*m+1]), [0 0], '-', 'Color', cw, 'LineWidth', 1 + 4*w); end
  plot(xs(1:2:end), 0*xs(1:2:end), 'o', 'MarkerSize', 7, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', cA, 'LineWidth', 1.2);
  plot(xs(2:2:end), 0*xs(2:2:end), 'o', 'MarkerSize', 7, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', cB, 'LineWidth', 1.2);
  ycirc = [0.42, -0.42];
  for s = 1:numel(states)
    p = abs(states{s}).^2;
    for j = 1:2*N
      if p(j) > 1e-4
        rad = 0.28*sqrt(p(j)/max(p));                      % area ~ |psi|^2
        th = linspace(0, 2*pi, 40);
        col = cA; if mod(j, 2) == 0, col = cB; end
        patch(xs(j) + rad*cos(th), ycirc(s) + rad*sin(th), col, 'EdgeColor', 'none');
      end
    end
  end
  text(-0.6, 0.85, cases{r,3}, 'FontWeight', 'bold', 'FontSize', 12);
  text(-0.6, -0.95, ['circle area = |\psi|^2 of ' lab], 'FontSize', 10);
  text(-0.6, -1.2, 'sites: A red, B blue;  bond width ~ hopping (v grey, w orange)', 'FontSize', 9);
  axis equal off; axis([-0.7 N -1.3 1.0]);
  % ---- bulk bands + open-chain levels ----
  ax = axes('Position', [0.66, 0.56 - (r-1)*0.48, 0.30, 0.34]); hold on;
  k = linspace(-pi, pi, 400); Eb = abs(v + w*exp(1i*k));
  fill([-pi pi pi -pi], abs(v - w)*[-1 -1 1 1], ...
       [0.95 0.95 0.95], 'EdgeColor', 'none');             % shaded gap
  plot(k, Eb, 'k-', 'LineWidth', 1.8); plot(k, -Eb, 'k-', 'LineWidth', 1.8);
  N2 = 40; H2 = zeros(2*N2);
  for m = 1:N2, H2(2*m, 2*m-1) = v; if m < N2, H2(2*m+1, 2*m) = w; end, end
  E2 = eig(H2 + H2');
  for e = E2'
    col = [0.5 0.5 0.5]; lw = 1; if abs(e) < 1e-6, col = [0 0.6 0]; lw = 3; end
    plot([pi + 0.15, pi + 0.55], [e e], '-', 'Color', col, 'LineWidth', lw);
  end
  nz = sum(abs(E2) < 1e-6);
  text(pi + 0.35, 2.15, 'open chain', 'HorizontalAlignment', 'center', 'FontSize', 9);
  if nz > 0
    text(pi + 0.65, 0, sprintf('%d zero modes', nz), 'Color', [0 0.5 0], 'FontWeight', 'bold');
  else
    text(pi + 0.65, 0, 'no states in the gap', 'Color', [0.4 0.4 0.4]);
  end
  xlim([-pi pi + 2.2]); ylim([-2 2]); box off;
  set(gca, 'XTick', [-pi 0 pi], 'XTickLabel', {'-\pi', '0', '\pi'});
  xlabel('k (bulk, infinite chain)'); ylabel('E');
  title(sprintf('bulk bands (gap shaded) and open-chain levels, %d cells', N2), 'FontSize', 11);
end
print(f, fullfile(here, 'ssh_bulk_edge.png'), '-dpng', '-r150'); close(f);
disp('SSH bulk-edge figure written.');
