function re_arrow(p0, d, col, lw, sty)
% Arrow from point p0 along vector d (data units; use with axis equal). Head = 12% of the length.
if nargin < 5, sty = '-'; end
L = norm(d); if L == 0, return; end
t = d(:).'/L; nrm = [-t(2) t(1)]; tip = p0 + d(:).'; hs = 0.12*L; base = tip - hs*t;
plot([p0(1) base(1)], [p0(2) base(2)], sty, 'Color', col, 'LineWidth', lw);
P = [tip; base + 0.4*hs*nrm; base - 0.4*hs*nrm];
patch(P(:,1), P(:,2), col, 'EdgeColor', col);
end
