function draw_stars(x, y, ro, ri, col)
% four-armed stars (8-vertex polygons, alternating outer/inner radius), arms along x and y
th = (0:7)'*pi/4; rr = repmat([ro; ri], 4, 1);
X = rr.*cos(th) + x(:)'; Y = rr.*sin(th) + y(:)';
patch(X, Y, col, 'EdgeColor', 'k', 'LineWidth', 0.3);
end
