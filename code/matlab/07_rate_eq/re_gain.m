function [g, dg] = re_gain(N, p)
% Logarithmic QW gain g = g0 ln(N/Ntr) (1/cm) and differential gain dg/dN = g0/N (cm^2).
N  = max(N, 1e10);
g  = p.g0*log(N/p.Ntr);
dg = p.g0./N;
end
