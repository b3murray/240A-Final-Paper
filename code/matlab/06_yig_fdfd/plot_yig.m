function plot_yig(here, name)
% Figures from yig_<name>.mat: three snapshots of the steady-state field at different times in one
% period (Re[Ez exp(-i w t)]), the time-independent amplitude |Ez| in dB, and a GIF over one period.
S = load(fullfile(here, ['yig_' name '.mat']));
w = 2*pi*S.f; T = 1/S.f;
ttl = sprintf('%s, f = %.3f c/a: YIG rods (top) | dielectric rods (bottom), metal plate as defect', S.cs.label, S.f);
fig = figure('Position', [50 50 1700 820], 'Color', 'w', 'Visible', 'off');
pos = {[0.05 0.53 0.40 0.34], [0.53 0.53 0.40 0.34], [0.05 0.08 0.40 0.34], [0.53 0.08 0.40 0.34]};
tt = [0 1 2]*T/6; lbl = {'0', 'T/6', 'T/3'};
for k = 1:3
  ax = axes('Position', pos{k});
  draw_field(S.Ez, S.x, S.y, S.xsrc, S.ysrc, S.xpec, S.ypec, 'signed', w*tt(k));
  title(sprintf('Re[E_z e^{-i\\omega t}] at t = %s', lbl{k}), 'FontSize', 11);
  if k == 2, cb = colorbar; set(ax, 'Position', pos{k}); set(cb, 'Position', [0.94 0.53 0.01 0.34]); ylabel(cb, 'E_z / reference peak (saturates at 0.5)'); end
end
ax = axes('Position', pos{4});
draw_field(S.Ez, S.x, S.y, S.xsrc, S.ysrc, S.xpec, S.ypec, 'dB', 0);
title('|E_z| in dB (the same at every time)', 'FontSize', 11);
cb = colorbar; set(ax, 'Position', pos{4}); set(cb, 'Position', [0.94 0.08 0.01 0.34]); ylabel(cb, '|E_z| (dB rel. reference peak)');
annotation(fig, 'textbox', [0 0.91 1 0.08], 'String', ttl, 'EdgeColor', 'none', ...
  'HorizontalAlignment', 'center', 'FontSize', 13, 'FontWeight', 'bold');
print(fig, fullfile(here, ['yig_' name '_snapshots.png']), '-dpng', '-r130'); close(fig);

gifname = fullfile(here, ['yig_' name '.gif']);
fig = figure('Position', [50 50 1000 520], 'Color', 'w', 'Visible', 'off');
nfr = 24;
for k = 1:nfr
  clf(fig); ax = axes('Position', [0.07 0.12 0.80 0.70]);
  draw_field(S.Ez, S.x, S.y, S.xsrc, S.ysrc, S.xpec, S.ypec, 'signed', 2*pi*(k-1)/nfr);
  cb = colorbar; set(ax, 'Position', [0.07 0.12 0.80 0.70]); set(cb, 'Position', [0.90 0.12 0.015 0.70]);
  title({S.cs.label, sprintf('Re[E_z e^{-i\\omega t}],  t = %.2f T', (k-1)/nfr)}, 'FontSize', 11);
  save_gif_frame(fig, gifname, k == 1, 0.08, 80);
end
close(fig);
end
