function H = qwz_realspace(umap, periodic_x)
% QWZ tight-binding Hamiltonian on an Lx x Ly lattice (sparse, 2 orbitals/site).
%   umap(x,y)  : on-site mass u at each site (picks the "material")
%   periodic_x : true (default) -> wrap in x; y is always open.
% Basis index of (x, y, orbital o):  2*((y-1)*Lx + (x-1)) + o
% Terms (Asboth et al. Ch. 6):  u*sz on site,  (sz + i*sx)/2 to the +x neighbour,
% (sz + i*sy)/2 to the +y neighbour, plus Hermitian conjugates.
if nargin < 2, periodic_x = true; end
[Lx, Ly] = size(umap);
sx = [0 1; 1 0]; sy = [0 -1i; 1i 0]; sz = [1 0; 0 -1];
Tx = (sz + 1i*sx)/2;  Ty = (sz + 1i*sy)/2;
site = @(x, y) (y-1)*Lx + (x-1) + 1;          % site number 1..Lx*Ly
Ns = Lx*Ly;
% on-site
H = kron(spdiags(umap(:), 0, Ns, Ns), sparse(sz));
% x bonds
[x, y] = ndgrid(1:Lx, 1:Ly);
if periodic_x, keep = true(size(x)); else, keep = x < Lx; end
x1 = mod(x, Lx) + 1;
i = site(x(keep), y(keep)); j = site(x1(keep), y(keep));
Bx = sparse(j, i, 1, Ns, Ns);                  % |j><i|, j = i + x
H = H + kron(Bx, sparse(Tx)) + kron(Bx, sparse(Tx))';
% y bonds (open)
keep = y < Ly;
i = site(x(keep), y(keep)); j = site(x(keep), y(keep) + 1);
By = sparse(j, i, 1, Ns, Ns);
H = H + kron(By, sparse(Ty)) + kron(By, sparse(Ty))';
end
