function [N, S] = re_steady(G, p)
% Steady state for constant generation G (with beta_sp kept, so it is smooth through threshold).
% From dS/dt = 0:  S(N) = Gamma beta N/tau_sp / (1/tau_p - Gamma vg g(N)),  valid for N < Nth.
Sof = @(N) p.Gam*p.beta*N/p.tau_sp ./ (1/p.tau_p - p.Gam*p.vg*re_gain(N, p));
f   = @(N) G - N/p.tau_n - p.vg*re_gain(N, p).*Sof(N);
N = fzero(f, [min(1e12, 0.5*G*p.tau_n), p.Nth*(1 - 1e-13)], optimset('TolX', 1e3));
S = Sof(N);
end
