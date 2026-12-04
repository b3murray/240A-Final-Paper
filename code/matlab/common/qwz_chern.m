function C = qwz_chern(u, Nk)
% Chern number of the lower QWZ band, H(k) = sin kx sx + sin ky sy + (u + cos kx + cos ky) sz,
% by the Fukui-Hatsugai-Suzuki lattice method (gauge invariant, integer by construction).
if nargin < 2, Nk = 40; end
k = 2*pi*(0:Nk-1)/Nk;
sx = [0 1; 1 0]; sy = [0 -1i; 1i 0]; sz = [1 0; 0 -1];
V = zeros(2, Nk, Nk);
for a = 1:Nk
  for b = 1:Nk
    h = sin(k(a))*sx + sin(k(b))*sy + (u + cos(k(a)) + cos(k(b)))*sz;
    [vec, E] = eig(h); [~, o] = sort(real(diag(E)));
    V(:, a, b) = vec(:, o(1));
  end
end
F = 0;
for a = 1:Nk
  for b = 1:Nk
    a1 = mod(a, Nk) + 1; b1 = mod(b, Nk) + 1;
    U1 = V(:,a,b)'*V(:,a1,b);   U2 = V(:,a1,b)'*V(:,a1,b1);
    U3 = V(:,a1,b1)'*V(:,a,b1); U4 = V(:,a,b1)'*V(:,a,b);
    F = F + angle(U1*U2*U3*U4);
  end
end
C = round(F/(2*pi));
end
