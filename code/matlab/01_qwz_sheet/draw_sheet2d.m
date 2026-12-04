function draw_sheet2d(psi, Lx, Ly, yI, src, mode, ttl, showcb, pk)
% Top view of the lattice with the field on it, no interpolation (one pixel = one site).
%   mode 'signed' : real part of the stronger orbital (the one with more total weight in this frame),
%                   after removing one global phase (set so the largest value is real and positive;
%                   a global phase has no physical meaning). Red-white-blue, symmetric limits.
%   mode 'dB'     : amplitude sqrt(|psi_1|^2+|psi_2|^2) in dB relative to pk, grayscale
%   pk (optional) : reference amplitude for BOTH colour scales. Pass the same pk for every frame and case
%                   so that frames can be compared (a weak field then looks weak). Default: the frame's own peak.
% The lattice is drawn on top: every site as a small dot (darker in A, lighter in B).
% Dashed line = interface (between rows yI and yI+1); white dot = source site.
P = reshape(psi, 2, Lx, Ly);
switch mode
  case 'signed'
    if nargin < 9 || isempty(pk), pk = max(max(sqrt(sum(abs(P).^2, 1)))); end
    w = sum(sum(abs(P).^2, 2), 3); [~, o] = max(w(:));
    Z = reshape(P(o, :, :), Lx, Ly);
    [~, im] = max(abs(Z(:))); Z = Z*exp(-1i*angle(Z(im)));
    F = real(Z);
    lim = pk;
    imagesc(1:Lx, 1:Ly, F.'); caxis([-lim lim]);
    colormap(gca, rwb(256));
    if showcb
      cb = colorbar; ylabel(cb, 'signed field / reference peak');
      set(cb, 'YTick', [-lim 0 lim], 'YTickLabel', {'-1', '0', '1'});
    end
    meshcol = [0.45 0.45 0.45];
  otherwise
    A = reshape(sqrt(sum(abs(P).^2, 1)), Lx, Ly);
    if nargin < 9 || isempty(pk), pk = max(A(:)); end
    dB = 20*log10(A/pk + 1e-12);
    imagesc(1:Lx, 1:Ly, max(dB, -45).'); caxis([-45 0]);
    colormap(gca, flipud(gray(256)));
    if showcb, cb = colorbar; ylabel(cb, 'amplitude (dB rel. to reference peak)'); end
    meshcol = [0.55 0.55 0.55];
end
axis xy image; hold on;
% lattice sites as small dots (every site of the mesh), coloured by material
[X, Y] = ndgrid(1:Lx, 1:Ly);
inA = Y > yI;
plot(X(inA), Y(inA), '.', 'MarkerSize', 3, 'Color', [0.35 0.35 0.35]);
plot(X(~inA), Y(~inA), '.', 'MarkerSize', 3, 'Color', [0.65 0.65 0.65]);
text(2, yI + 9, 'A', 'FontWeight', 'bold', 'FontSize', 12, 'BackgroundColor', 'w');
text(2, yI - 8, 'B', 'FontWeight', 'bold', 'FontSize', 12, 'BackgroundColor', 'w');
plot([0.5 Lx+0.5], [yI+0.5 yI+0.5], 'k--', 'LineWidth', 1.6);
plot(src(1), src(2), 'o', 'MarkerSize', 7, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', 'LineWidth', 1);
xlabel('x (sites)'); ylabel('y (sites)');
if ~isempty(ttl), title(ttl, 'FontSize', 11); end
hold off;
end
