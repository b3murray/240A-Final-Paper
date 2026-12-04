%% re_fit_LL.m  (optional, about 10 min in Octave)
% Grid fit of tau_p and beta_sp to the paper's Fig. 3d light-light curve (digitized), holding the
% other parameters of re_params.m fixed. Model of what is detected per pulse:
%   E_det = A * ( integral S dt + kappa * integral N dt )
% (lasing-mode photons plus broadband PL that scales with the carrier density).
% A and kappa are fitted for every (tau_p, beta) pair; the score is the squared error of log(E).
clear; here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end; addpath(here);
p0 = re_params(); LL = csvread(fullfile(here, 'paper_fig3d_LL.csv'), 1, 0); y = log(LL(:,2));
tps = (0.36:0.01:0.40)*1e-12; betas = [7e-4 1e-3 1.4e-3 2e-3]; kaps = logspace(-9, -3, 61);
best = struct('r', Inf);
for a = 1:numel(tps)
  for b = 1:numel(betas)
    p = p0; p.tau_p = tps(a); p.beta = betas(b);
    p.Nth = p.Ntr*exp(1/(p.Gam*p.vg*p.tau_p*p.g0)); p.Gth = p.Nth/p.tau_n;
    ES = zeros(size(y)); EN = ES;
    for i = 1:numel(y), [t, N, S] = re_pulse(LL(i,1), p); ES(i) = trapz(t, S); EN(i) = trapz(t, N); end
    for kp = kaps
      m = log(ES + kp*EN); A = mean(y - m); r = sum((y - m - A).^2);
      if r < best.r, best = struct('r', r, 'tau_p', tps(a), 'beta', betas(b), 'kappa', kp); end
    end
    printf('tau_p = %.2f ps, beta = %.1e : best so far rss = %.3f\n', tps(a)*1e12, betas(b), best.r);
  end
end
printf('\nBEST: tau_p = %.3f ps (Q = %.0f), beta = %.2g, kappa = %.3g, rss = %.3f\n', best.tau_p*1e12, ...
       2*pi*p0.c/p0.lam*best.tau_p, best.beta, best.kappa, best.r);
