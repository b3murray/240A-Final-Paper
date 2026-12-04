function E = re_eig(J)
% Right/left eigenvectors, biorthogonal normalisation, Petermann-like factor and SVD of a 2x2 J.
%  right:  J v_i = lam_i v_i          (columns of V, each unit length)
%  left :  w_i^T J = lam_i w_i^T      (rows of W = inv(V), so W*V = I : biorthogonal)
%  K_i  = |w_i|^2 |v_i|^2 / |w_i v_i|^2 = |w_i|^2 here  (K = 1 for a normal matrix, -> inf at an EP)
[V, L] = eig(J); lam = diag(L);
[~, k] = sort(real(lam), 'descend'); lam = lam(k); V = V(:, k);   % slowest first
for i = 1:2, V(:, i) = V(:, i)/norm(V(:, i)); end
W = inv(V);
K = [norm(W(1, :))^2, norm(W(2, :))^2];
[U, Sg, Vs] = svd(J);
E.lam = lam; E.V = V; E.W = W; E.K = K; E.sv = diag(Sg); E.U = U; E.Vs = Vs;
E.disc = trace(J)^2 - 4*det(J);   % < 0: complex pair (relaxation oscillation); = 0: exceptional point
end
