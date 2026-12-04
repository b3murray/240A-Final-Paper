function J = re_jacobian(N, S, p)
% Jacobian of the rate equations at (N, S):  d(dN/dt, dS/dt)/d(N, S).
[g, dg] = re_gain(N, p);
J = [ -1/p.tau_n - p.vg*dg*S,                       -p.vg*g; ...
       p.Gam*p.vg*dg*S + p.Gam*p.beta/p.tau_sp,       p.Gam*p.vg*g - 1/p.tau_p ];
end
