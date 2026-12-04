function G = re_rho2G(rho_avg, p)
% Average pump density rho_avg (uW/um^2) -> PEAK generation rate in the wells (1/cm^3/s)
% for a Gaussian pulse of FWHM p.T at rate p.frep:  G = eta * I_peak / (hbar omega_p * d_w).
I_avg  = rho_avg*1e-6/1e-8;                 % W/cm^2
I_peak = I_avg/(p.frep*p.T*sqrt(pi/(4*log(2))));   % Gaussian area = 1.0645 * FWHM * peak
G = p.eta*I_peak/(p.Ep*p.dw);
end
