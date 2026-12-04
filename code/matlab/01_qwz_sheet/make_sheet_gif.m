function make_sheet_gif(here, name)
% Animated GIF of qwz_sheet_<name>.mat: signed field (left) and amplitude in dB (right), fixed colour scale.
S = load(fullfile(here, ['qwz_sheet_' name '.mat']));
pk = sheet_reference_peak(here); src = [S.xsrc S.ysrc];
gifname = fullfile(here, ['qwz_sheet_' name '.gif']);
f = figure('Position', [50 50 1300 420], 'Color', 'w', 'Visible', 'off');
for k = 1:numel(S.frames)
  clf(f);
  axes('Position', [0.05 0.12 0.38 0.66]);
  draw_sheet2d(S.frames{k}, S.Lx, S.Ly, S.yI, src, 'signed', 'signed field', true, pk);
  ylim([S.yI - 12.5, S.yI + 12.5]);
  axes('Position', [0.55 0.12 0.38 0.66]);
  draw_sheet2d(S.frames{k}, S.Lx, S.Ly, S.yI, src, 'dB', 'amplitude (dB)', true, pk);
  ylim([S.yI - 12.5, S.yI + 12.5]);
  annotation(f, 'textbox', [0 0.86 1 0.12], 'String', sprintf('%s     t = %.0f', S.ttl, S.tframes(k)), ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', 'FontSize', 11, 'FontWeight', 'bold');
  save_gif_frame(f, gifname, k == 1, 0.12, 80);
end
close(f);
end
