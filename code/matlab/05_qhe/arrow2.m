function arrow2(x0, y0, dx, dy, col)
% filled arrowhead with a short shaft, data units
L = hypot(dx, dy); t = [dx dy]/L; n = [-t(2) t(1)]; hs = 0.18;
tip = [x0 + dx, y0 + dy]; base = tip - hs*t;
plot([x0 base(1)], [y0 base(2)], '-', 'Color', col, 'LineWidth', 2);
P = [tip; base + 0.5*hs*n; base - 0.5*hs*n];
patch(P(:,1), P(:,2), col, 'EdgeColor', col);
end
