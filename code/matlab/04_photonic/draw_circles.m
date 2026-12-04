function draw_circles(x, y, r, col)
% many filled circles in one patch call
th = linspace(0, 2*pi, 25)'; th(end) = [];
X = r*cos(th) + x(:)'; Y = r*sin(th) + y(:)';
patch(X, Y, col, 'EdgeColor', 'none');
end
