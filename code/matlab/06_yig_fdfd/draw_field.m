function draw_field(Ez, x, y, xsrc, ysrc, xpec, ypec, mode, phase)
% Top view of the field with the crystal drawn on top (rod outlines), PML cropped away.
%   'signed' : Re(Ez * exp(-i*phase)) divided by the reference peak, red-white-blue, colour limits +-0.5
%              (values beyond are saturated). Reference peak = largest |Ez| more than 1a away from the source
%              (the point source itself is singular).
%   'dB'     : |Ez| in dB relative to that same peak, grayscale
% Dashed line = interface (y = 0), thick black line = metal plate, white dot = source.
[X, Y] = ndgrid(x, y);
far = hypot(X - xsrc, Y - ysrc) > 1 & abs(X) < max(x) - 2 & abs(Y) < max(y) - 2;
pk = max(abs(Ez(far)));
if strcmp(mode, 'signed')
  F = real(Ez*exp(-1i*phase))/pk;
  imagesc(x, y, F.'); caxis([-0.5 0.5]); colormap(gca, rwb_map(256));
  rc = [0.25 0.25 0.25];
else
  F = 20*log10(abs(Ez)/pk + 1e-12);
  imagesc(x, y, max(F, -45).'); caxis([-45 0]); colormap(gca, flipud(gray(256)));
  rc = [0.45 0.45 0.45];
end
axis xy image; hold on;
xl = [min(x) + 2.5, max(x) - 2.5]; yl = [-4.5, 5.5];
% rod outlines: YIG (r = 0.11) above the interface, dielectric (r = 0.31) below
th = [linspace(0, 2*pi, 25) NaN]';
[cx, cy] = ndgrid(ceil(xl(1)):floor(xl(2)) - 1, 0:floor(yl(2)) - 1);
cx = cx(:)' + 0.5; cy = cy(:)' + 0.5;
P = 0.11*[cos(th) sin(th)];
plot(reshape(P(:,1) + cx, [], 1), reshape(P(:,2) + cy, [], 1), '-', 'Color', rc, 'LineWidth', 0.6);
[cx, cy] = ndgrid(ceil(xl(1)):floor(xl(2)) - 1, ceil(yl(1)):-1);
cx = cx(:)' + 0.5; cy = cy(:)' + 0.5;
P = 0.31*[cos(th) sin(th)];
plot(reshape(P(:,1) + cx, [], 1), reshape(P(:,2) + cy, [], 1), '-', 'Color', rc, 'LineWidth', 0.6);
plot(xl, [0 0], 'k--', 'LineWidth', 1.4);
plot([xpec xpec], ypec, 'k-', 'LineWidth', 3.5);
plot(xsrc, ysrc, 'o', 'MarkerSize', 7, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k');
axis([xl yl]); xlabel('x (a)'); ylabel('y (a)');
text(xl(1) + 0.3, yl(2) - 0.6, 'YIG rods', 'FontWeight', 'bold', 'BackgroundColor', 'w', 'FontSize', 8);
text(xl(1) + 0.3, yl(1) + 0.6, 'dielectric rods', 'FontWeight', 'bold', 'BackgroundColor', 'w', 'FontSize', 8);
hold off;
end
