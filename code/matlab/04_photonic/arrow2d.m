function arrow2d(x0, y0, dx, dy, col, lw, hs)
% straight arrow from (x0,y0) to (x0+dx, y0+dy) with a filled head of size hs (data units)
L = hypot(dx, dy); t = [dx dy]/L; n = [-t(2) t(1)];
tip = [x0 + dx, y0 + dy]; base = tip - hs*t;
plot([x0 base(1)], [y0 base(2)], '-', 'Color', col, 'LineWidth', lw);
P = [tip; base + 0.45*hs*n; base - 0.45*hs*n];
patch(P(:,1), P(:,2), col, 'EdgeColor', col);
end
