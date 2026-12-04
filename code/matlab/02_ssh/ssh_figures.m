%% ssh_figures.m
% SSH model figures (Asboth et al., Ch. 1). Everything is computed from
%   H = sum_m [ v |m,B><m,A| + w |m+1,A><m,B| + h.c. ]
%   bulk:  H(k) = d_x sx + d_y sy,  d_x = v + w cos k,  d_y = w sin k,  E = +-|d|
% Outputs (next to this file):
%   ssh_chain.png     chain with A/B sites, intracell v and intercell w bonds, unit cells
%   ssh_bands.png     bulk bands for v>w, v=w, v<w
%   ssh_winding.png   path of d(k) as k goes 0 -> 2pi, with the origin; winding number computed
%   ssh_open_chain.png  open chain spectrum (zero modes only when v<w) and the edge-state amplitude
% Runs in MATLAB and GNU Octave (tested in Octave).
clear; close all;
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
cA = [0.85 0.20 0.15]; cB = [0.15 0.35 0.80]; cv = [0.20 0.20 0.20]; cw = [0.95 0.55 0.10];
cases = {1.0, 0.5, 'trivial  (v > w)'; 0.5, 1.0, 'topological  (v < w)'};

%% ---------- 1. chain schematic ----------
f = figure('Position', [50 50 1300 520], 'Color', 'w', 'Visible', 'off');
for r = 1:2
  v = cases{r,1}; w = cases{r,2};
  ax = axes('Position', [0.03, 0.55 - (r-1)*0.48, 0.94, 0.38]); hold on;
  Ncell = 5; a = 1; xA = (0:Ncell-1)*a; xB = xA + 0.42*a;
  for m = 1:Ncell   % unit-cell boxes
    rectangle('Position', [xA(m)-0.12, -0.22, 0.66, 0.44], 'Curvature', 0.3, ...
              'EdgeColor', [0.6 0.6 0.6], 'LineStyle', '--');
    text(xA(m)+0.21, -0.36, sprintf('m = %d', m), 'HorizontalAlignment', 'center', 'FontSize', 10);
  end
  for m = 1:Ncell   % intracell v bonds (thickness ~ hopping)
    plot([xA(m) xB(m)], [0 0], '-', 'Color', cv, 'LineWidth', 1 + 5*v);
    text((xA(m)+xB(m))/2, 0.11, 'v', 'FontSize', 13, 'FontAngle', 'italic', 'HorizontalAlignment', 'center');
  end
  for m = 1:Ncell-1 % intercell w bonds
    plot([xB(m) xA(m+1)], [0 0], '-', 'Color', cw, 'LineWidth', 1 + 5*w);
    text((xB(m)+xA(m+1))/2, 0.11, 'w', 'FontSize', 13, 'FontAngle', 'italic', ...
         'HorizontalAlignment', 'center', 'Color', cw*0.8);
  end
  plot(xA, 0*xA, 'o', 'MarkerSize', 16, 'MarkerFaceColor', cA, 'MarkerEdgeColor', 'k');
  plot(xB, 0*xB, 'o', 'MarkerSize', 16, 'MarkerFaceColor', cB, 'MarkerEdgeColor', 'k');
  for m = 1:Ncell
    text(xA(m), 0, 'A', 'Color', 'w', 'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'FontSize', 9);
    text(xB(m), 0, 'B', 'Color', 'w', 'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'FontSize', 9);
  end
  text(-0.35, 0.30, sprintf('%s:   v = %g,  w = %g', cases{r,3}, v, w), 'FontSize', 12, 'FontWeight', 'bold');
  if r == 2  % mark the unpaired end sites of the topological chain
    plot(xA(1), 0, 'o', 'MarkerSize', 26, 'Color', [0 0.6 0], 'LineWidth', 2);
    plot(xB(end), 0, 'o', 'MarkerSize', 26, 'Color', [0 0.6 0], 'LineWidth', 2);
    text(xB(end)+0.12, 0.22, 'unpaired end sites', 'Color', [0 0.5 0], 'FontSize', 10);
  end
  axis([-0.4 Ncell-0.1 -0.45 0.42]); axis off;
end
print(f, fullfile(here, 'ssh_chain.png'), '-dpng', '-r150'); close(f);

%% ---------- 2. bulk bands ----------
k = linspace(-pi, pi, 401);
bc = {1.0, 0.5, 'v = 1, w = 0.5 (trivial)'; 1.0, 1.0, 'v = w = 1 (gap closes)'; 0.5, 1.0, 'v = 0.5, w = 1 (topological)'};
f = figure('Position', [50 50 1300 440], 'Color', 'w', 'Visible', 'off');
for r = 1:3
  v = bc{r,1}; w = bc{r,2};
  E = abs(v + w*exp(1i*k));
  axes('Position', [0.06 + (r-1)*0.325, 0.14, 0.27, 0.72]); hold on;
  plot(k, E, '-', 'Color', cB, 'LineWidth', 2); plot(k, -E, '-', 'Color', cA, 'LineWidth', 2);
  plot([-pi pi], [0 0], 'k:');
  title(bc{r,3}, 'FontSize', 12);
  xlabel('k (units of 1/a)'); ylabel('E'); xlim([-pi pi]); ylim([-2.2 2.2]); box on;
  set(gca, 'XTick', [-pi 0 pi], 'XTickLabel', {'-\pi', '0', '\pi'});
  text(0, 0.15 + abs(v - w)/2 , sprintf('gap = %.1f', 2*abs(v - w)), 'HorizontalAlignment', 'center');
end
print(f, fullfile(here, 'ssh_bands.png'), '-dpng', '-r150'); close(f);

%% ---------- 3. winding of d(k) ----------
f = figure('Position', [50 50 1100 520], 'Color', 'w', 'Visible', 'off');
kk = linspace(0, 2*pi, 400);
for r = 1:2
  v = cases{r,1}; w = cases{r,2};
  dx = v + w*cos(kk); dy = w*sin(kk);
  ph = unwrap(atan2(dy, dx));
  nu = round((ph(end) - ph(1))/(2*pi));       % winding number, counted numerically
  subplot(1, 2, r); hold on;
  % shade the region swept, colour the path by k
  scatter(dx, dy, 14, kk, 'filled');
  colormap(hsv(256));
  % arrows showing the direction of increasing k
  for ka = [0.25 0.75 1.25 1.75]*pi
    i = find(kk >= ka, 1);
    t = [dx(i+2)-dx(i), dy(i+2)-dy(i)]; t = t/norm(t); nrm = [-t(2) t(1)]; L = 0.09;
    tip = [dx(i) dy(i)] + 0.5*L*t;                   % filled arrowhead pointing along +k
    P = [tip; tip - L*t + 0.5*L*nrm; tip - L*t - 0.5*L*nrm];
    patch(P(:,1), P(:,2), 'k', 'EdgeColor', 'k');
  end
  plot(0, 0, 'k+', 'MarkerSize', 14, 'LineWidth', 2);
  text(0.05, -0.12, 'origin', 'FontSize', 10);
  plot([-1.7 1.7], [0 0], 'Color', [0.7 0.7 0.7]); plot([0 0], [-1.3 1.3], 'Color', [0.7 0.7 0.7]);
  plot(dx(1), dy(1), 'ko', 'MarkerFaceColor', 'k');
  text(dx(1)+0.05, dy(1)+0.1, 'k = 0, 2\pi', 'FontSize', 10);
  plot(v, 0, 'x', 'Color', [0.5 0.5 0.5], 'MarkerSize', 8);
  axis equal; axis([-0.7 1.7 -1.25 1.25]); box on;
  xlabel('d_x = v + w cos k'); ylabel('d_y = w sin k');
  title(sprintf('%s:  winding number = %d', cases{r,3}, nu), 'FontSize', 12);
  cb = colorbar; ylabel(cb, 'k'); caxis([0 2*pi]);
  set(cb, 'YTick', [0 pi 2*pi], 'YTickLabel', {'0', '\pi', '2\pi'});
end
print(f, fullfile(here, 'ssh_winding.png'), '-dpng', '-r150'); close(f);

%% ---------- 4. open chain: zero modes on the edges ----------
N = 20;
f = figure('Position', [50 50 1200 760], 'Color', 'w', 'Visible', 'off');
for r = 1:2
  v = cases{r,1}; w = cases{r,2};
  Hc = zeros(2*N);
  for m = 1:N
    Hc(2*m, 2*m-1) = v;                          % B_m <- A_m
    if m < N, Hc(2*m+1, 2*m) = w; end            % A_{m+1} <- B_m
  end
  Hc = Hc + Hc';
  [V, D] = eig(Hc); E = diag(D);
  subplot(2, 2, r); hold on;
  plot(1:2*N, E, 'ko', 'MarkerFaceColor', [0.6 0.6 0.6], 'MarkerSize', 5);
  z = abs(E) < 1e-3;
  plot(find(z), E(z), 'o', 'MarkerFaceColor', [0 0.7 0], 'MarkerEdgeColor', 'k', 'MarkerSize', 8);
  title(sprintf('%s: open chain, %d cells', cases{r,3}, N), 'FontSize', 11);
  xlabel('eigenvalue index'); ylabel('E'); ylim([-2 2]); box on;
  text(2, 1.6, sprintf('states with E = 0: %d', sum(z)));
  subplot(2, 2, 2 + r); hold on;
  [~, i0] = min(abs(E)); psi = V(:, i0);
  if sum(z) == 2   % rotate the two zero modes into the left-edge and right-edge ones
    psiL = V(:, z)*(V(1, z)')/norm(V(1, z)); psi = psiL/norm(psiL);
  end
  bar(1:2:2*N, abs(psi(1:2:end)).^2, 0.4, 'FaceColor', cA, 'EdgeColor', 'none');
  bar(2:2:2*N, abs(psi(2:2:end)).^2, 0.4, 'FaceColor', cB, 'EdgeColor', 'none');
  xlabel('site (odd = A, even = B)'); ylabel('|\psi|^2'); box on; xlim([0 2*N+1]);
  if sum(z) == 2
    title('left zero mode: lives only on A sites, decays into the bulk', 'FontSize', 11);
  else
    title('state closest to E = 0: spread over the whole chain', 'FontSize', 11);
  end
  legend({'A', 'B'}, 'Location', 'northeast');
end
print(f, fullfile(here, 'ssh_open_chain.png'), '-dpng', '-r150'); close(f);
disp('SSH figures written.');
