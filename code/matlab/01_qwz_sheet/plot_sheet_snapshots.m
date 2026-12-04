function plot_sheet_snapshots(here, name, ttl)
% Snapshot figure from qwz_sheet_<name>.mat: top row signed field, bottom row amplitude in dB.
S = load(fullfile(here, ['qwz_sheet_' name '.mat']));
pk = sheet_reference_peak(here);   % one fixed scale for every frame and every case
f = figure('Position', [50 50 2100 640], 'Color', 'w', 'Visible', 'off');
nT = numel(S.tsnap); w = 0.86/nT; src = [S.xsrc S.ysrc];
for k = 1:nT
  pos1 = [0.035 + (k-1)*w, 0.50, w - 0.025, 0.36]; ax = axes('Position', pos1);
  draw_sheet2d(S.psnaps{k}, S.Lx, S.Ly, S.yI, src, 'signed', sprintf('t = %g', S.tsnap(k)), false, pk);
  ylim([S.yI - 12.5, S.yI + 12.5]);   % rows 8..32 shown (the outer edges, far from the source, are cropped)
  if k == nT
    cb = colorbar; set(ax, 'Position', pos1); set(cb, 'Position', [0.915 0.50 0.01 0.36]);
    ylabel(cb, 'signed field / reference'); set(cb, 'YTick', caxis, 'YTickLabel', {'-1', '1'});
  end
  pos2 = [0.035 + (k-1)*w, 0.07, w - 0.025, 0.36]; ax = axes('Position', pos2);
  draw_sheet2d(S.psnaps{k}, S.Lx, S.Ly, S.yI, src, 'dB', '', false, pk);
  ylim([S.yI - 12.5, S.yI + 12.5]);
  if k == nT
    cb = colorbar; set(ax, 'Position', pos2); set(cb, 'Position', [0.915 0.07 0.01 0.36]);
    ylabel(cb, 'amplitude (dB rel. reference)');
  end
end
annotation(f, 'textbox', [0 0.91 1 0.08], 'String', {ttl, 'top: signed field, bottom: amplitude in dB. Same colour scale in every panel and every case (reference = peak of the travelling packet in the Chern-difference-1 case); the source site saturates while the pulse is on.'}, ...
  'EdgeColor', 'none', 'HorizontalAlignment', 'center', 'FontSize', 12, 'FontWeight', 'bold');
print(f, fullfile(here, ['qwz_sheet_' name '_snapshots.png']), '-dpng', '-r130');
close(f);
end
