function p = re_params()
% Parameters for the two-level (carrier N, photon S) laser rate equations, CGS units (cm, s).
%   dN/dt = G_p(t) - N/tau_n - v_g g(N) S
%   dS/dt = Gamma v_g g(N) S - S/tau_p + Gamma beta_sp N/tau_sp
% Tags: [paper] = Bahari et al., Nat. Phys. 17, 700 (2021); [textbook] = typical InGaAsP QW values
% (Coldren, Corzine & Masanovic, Diode Lasers and PICs, 2nd ed. 2012, ch. 2 and 4);
% [assumed] = not given anywhere, our choice; [fit] = fitted to the paper's Fig. 3d L-L curve.
p.c      = 2.998e10;            % cm/s
p.h      = 6.626e-34;           % J s
% ---- paper
p.lam_p  = 1064e-7;             % pump wavelength (cm)              [paper]
p.lam    = 1575e-7;             % lasing wavelength, QH ring 2 (cm)  [paper]
p.T      = 6e-9;                % pump pulse length (s), taken as Gaussian FWHM  [paper; shape assumed]
p.frep   = 290e3;               % repetition rate (Hz)              [paper]
p.rho_th_paper = 1.0;           % stated threshold, average pump density (uW/um^2)  [paper]
% ---- material / structure
p.dw     = 60e-7;               % total well thickness that holds the carriers (cm): 6 x 10 nm  [assumed]
p.eta    = 0.10;                % fraction of pump photons that end up as carriers in the wells  [assumed]
p.g0     = 2000;                % log-gain coefficient g = g0 ln(N/Ntr) (1/cm)   [textbook]
p.Ntr    = 1.8e18;              % transparency density (1/cm^3)                  [textbook]
p.tau_n  = 1e-9;                % carrier lifetime (s), incl. surface recombination at holes  [textbook/assumed]
p.tau_sp = 4e-9;                % radiative lifetime 1/(B N), B ~ 0.8e-10 cm^3/s at N ~ 3e18  [textbook]
p.ng     = 3.5;                 % group index of the lasing mode     [assumed]
p.Gam    = 0.2;                 % confinement factor                 [assumed]
% ---- fitted to Fig. 3d (re_fit_LL.m; holding the values above fixed)
p.tau_p  = 0.38e-12;            % photon lifetime (s)  -> Q = omega tau_p ~ 450   [fit]
p.beta   = 1.4e-3;              % spontaneous-emission coupling (range 0.7e-3 to 2e-3 fits)  [fit]
p.kappa  = 1.26e-7;             % detected background PL per carrier, relative to S  [fit]
% ---- derived
p.vg     = p.c/p.ng;
p.Ep     = p.h*p.c/p.lam_p;     % pump photon energy (J)
p.Nth    = p.Ntr*exp(1/(p.Gam*p.vg*p.tau_p*p.g0));   % Gamma vg g(Nth) tau_p = 1
p.Gth    = p.Nth/p.tau_n;       % CW threshold generation rate (1/cm^3/s), beta -> 0
p.G1     = re_rho2G(1.0, p);    % peak generation rate for 1 uW/um^2 average
p.rho_th_cw = p.Gth/p.G1;       % CW-equivalent threshold in the paper's units
end
