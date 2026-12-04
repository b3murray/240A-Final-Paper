function [t, N, S] = re_pulse(rho_avg, p, t)
% Time-domain solution for one Gaussian pump pulse (FWHM p.T) of average density rho_avg (uW/um^2).
% Carriers and photons start empty (3.4 us between pulses >> tau_n). Stiff: ode15s.
if nargin < 3, t = linspace(-15e-9, 15e-9, 3001); end
Gpk = re_rho2G(rho_avg, p);
opt = odeset('RelTol', 1e-7, 'AbsTol', [1e8 1e-2], 'MaxStep', 5e-12, 'InitialStep', 1e-14);
[t, y] = ode15s(@(tt, yy) re_rhs(tt, yy, p, Gpk), t, [1e12; 1], opt);
N = y(:, 1); S = y(:, 2);
end
