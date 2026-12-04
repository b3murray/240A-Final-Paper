function [sn, sh] = pml_profile(n, npml, sigma, w)
% PML stretch factors 1 + i*sigma*d^3/w at the nodes and half-nodes (d = depth into the PML, 0..1)
pn = (0:n-1)'; ph = pn + 0.5;
d = @(p) max(max(npml - p, p - (n - 1 - npml)), 0)/npml;
sn = 1 + 1i*sigma*d(pn).^3/w;  sh = 1 + 1i*sigma*d(ph).^3/w;
end
