function dy = re_rhs(t, y, p, Gpk)
% Rate equations with a Gaussian pump pulse of peak Gpk centred at t = 0.
% y = [N; S]. If Gpk < 0 the pump is constant at |Gpk| (CW).
if Gpk < 0, G = -Gpk; else, G = Gpk*exp(-4*log(2)*t.^2/p.T^2); end
N = y(1); S = y(2); g = re_gain(N, p);
dy = [G - N/p.tau_n - p.vg*g*S; ...
      p.Gam*p.vg*g*S - S/p.tau_p + p.Gam*p.beta*N/p.tau_sp];
end
