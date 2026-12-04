function J = re_jacobian_at(x, p)
% Jacobian at the steady state for constant pump G = x * G_th.
[N, S] = re_steady(x*p.Gth, p); J = re_jacobian(N, S, p);
end
