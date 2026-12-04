%% qwz_interface_bands.m
% Counts the interface modes directly: band structure E(kx) of the same two-material strip used in
% qwz_sheet_demo.m (periodic along x, 40 rows across, interface between rows 20 and 21).
% Bloch form along x:  H(kx) = sum over rows of  u_y sz + Tx e^{-i kx} + Tx' e^{+i kx},  plus Ty between rows.
% Each state is coloured by how much of it sits within 3 rows of the interface; states on the outer
% edges of the strip (rows 1 and 40) are grey. At E = 0 (the energy of the pulse in the sheet demo)
% the script counts interface crossings and the sign of their group velocity dE/dkx.
% Runs in MATLAB and GNU Octave (tested in Octave).
clear; close all;
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', 'common'));
Ly = 40; yI = 20;
cases = struct('name', {'dC0','dC1','dC2'}, 'uA', {4, 1, 1}, 'uB', {3, 3, -1});
sx = [0 1; 1 0]; sy = [0 -1i; 1i 0]; sz = [1 0; 0 -1];
Tx = (sz + 1i*sx)/2; Ty = (sz + 1i*sy)/2;
nk = 720; k = -pi + 2*pi*((0:nk-1) + 0.5)/nk;   % periodic grid, no duplicate point
rowsI = yI-2:yI+3;
f = figure('Position', [50 50 1600 520], 'Color', 'w', 'Visible', 'off');
for c = 1:3
  cs = cases(c);
  u = [cs.uB*ones(yI, 1); cs.uA*ones(Ly - yI, 1)];
  Hy = kron(diag(u), sz) + kron(diag(ones(Ly-1, 1), -1), Ty) + kron(diag(ones(Ly-1, 1), 1), Ty');
  E = zeros(2*Ly, nk); wI = E; wE = E; nR = 0; nL = 0; Vprev = [];
  for jj = 1:nk + 1
    j = mod(jj - 1, nk) + 1;   % the last step wraps from k = pi back to -pi
    H = Hy + kron(eye(Ly), Tx*exp(-1i*k(j)) + Tx'*exp(1i*k(j)));
    H = (H + H')/2;
    [V, D] = eig(H); [E(:, j), o] = sort(real(diag(D))); V = V(:, o);
    P = reshape(sum(reshape(abs(V).^2, 2, Ly, []), 1), Ly, []);   % row weights, Ly x 2Ly
    wI(:, j) = sum(P(rowsI, :), 1)'; wE(:, j) = sum(P([1:3, Ly-2:Ly], :), 1)';
    % follow each in-gap interface state to the next k by maximum overlap; count sign changes of E
    if jj > 1
      for b = find(abs(Eprev) < 1 & wIprev > 0.5)'
        [~, b2] = max(abs(V'*Vprev(:, b)));
        if sign(Eprev(b)) ~= sign(E(b2, j)) && sign(Eprev(b)) ~= 0
          if E(b2, j) > Eprev(b), nR = nR + 1; else, nL = nL + 1; end
        end
      end
    end
    Vprev = V; Eprev = E(:, j); wIprev = wI(:, j);
  end
  CA = qwz_chern(cs.uA); CB = qwz_chern(cs.uB);
  fprintf('%s: C_A=%+d C_B=%+d -> interface modes at E=0: %d moving +x, %d moving -x\n', cs.name, CA, CB, nR, nL);
  subplot(1, 3, c); hold on;
  K = repmat(k, 2*Ly, 1);
  edge = wE(:) > 0.5;
  plot(K(edge), E(edge), '.', 'Color', [0.7 0.7 0.7], 'MarkerSize', 3);
  bulk = ~edge & wI(:) < 0.5;
  plot(K(bulk), E(bulk), '.', 'Color', [0.2 0.2 0.2], 'MarkerSize', 2);
  itf = wI(:) >= 0.5;
  scatter(K(itf), E(itf), 6, [0.85 0.15 0.15], 'filled');
  plot([-pi pi], [0 0], 'b--', 'LineWidth', 1);
  xlim([-pi pi]); ylim([-3 3]); box on;
  set(gca, 'XTick', [-pi 0 pi], 'XTickLabel', {'-\pi', '0', '\pi'});
  xlabel('k_x'); ylabel('E');
  title({sprintf('C_A = %+d (top),  C_B = %+d (bottom)', CA, CB), ...
         sprintf('interface modes at E = 0: %d (moving +x: %d, -x: %d)', nR + nL, nR, nL)}, 'FontSize', 11);
end
annotation(f, 'textbox', [0 0.0 1 0.06], 'EdgeColor', 'none', 'HorizontalAlignment', 'center', 'FontSize', 10, ...
  'String', 'red: states on the interface   black: bulk   grey: outer edges of the strip   blue dashed: E = 0, the pulse energy in the sheet demo');
print(f, fullfile(here, 'qwz_interface_bands.png'), '-dpng', '-r150'); close(f);
