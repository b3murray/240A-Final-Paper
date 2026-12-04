function r = sheet_density(psi, Lx, Ly)
% |psi|^2 summed over the two orbitals, returned as an Lx x Ly map.
p = abs(reshape(psi, 2, Lx, Ly)).^2;
r = reshape(sum(p, 1), Lx, Ly);
end
