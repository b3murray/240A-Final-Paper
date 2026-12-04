%% qwz_sheet_demo.m
% Solid-state "Chern difference" demo on ONE flat 2D sheet made of two materials.
%
% Model: Qi-Wu-Zhang (QWZ) two-band tight-binding model (Asboth et al., Ch. 6),
%   H(k) = sin(kx) sx + sin(ky) sy + (u + cos kx + cos ky) sz
% Real-space version (common/qwz_realspace.m): on-site u*sz, hop (sz + i sx)/2 to
% the +x neighbour, (sz + i sy)/2 to the +y neighbour, plus Hermitian conjugates.
% The on-site mass u picks the "material":  |u|>2 -> C=0;  0<u<2 -> C=+1;  -2<u<0 -> C=-1
% (the Chern numbers are computed below, not assumed).
%
% The sheet is periodic in x (a cylinder, drawn flat) and open in y.
% Rows y = 1..20 are material B, rows 21..40 are material A. Three cases, same code,
% only u_A and u_B change:
%   dC0 : A u=4 (C=0),  B u=3 (C=0)    control, no Chern difference
%   dC1 : A u=1 (C=+1), B u=3 (C=0)    Chern difference 1
%   dC2 : A u=1 (C=+1), B u=-1 (C=-1)  Chern difference 2
%
% Excitation: one orbital of one site, 2 rows INSIDE material B (below the interface),
% is driven by a short pulse at energy E0 = 0 (middle of both bulk gaps):
%   i dpsi/dt = H psi + s * exp(-(t-t0)^2/(2 tau^2)) * exp(-i E0 t)
% The pulse's energy spread (about 1/tau = 0.25) fits inside the gap (about -1..1),
% so there are no bulk states it can feed. It is integrated with Crank-Nicolson.
% After the pulse is over, whatever is left must live in states at E ~ 0, which in a
% gapped bulk can only be interface states.
%
% Outputs next to this file: qwz_sheet_<case>_snapshots.png, qwz_sheet_<case>.gif,
% qwz_sheet_<case>.mat, and a printed summary.
% Runs in MATLAB (R2016b+) and GNU Octave 8 (tested in Octave).

clear; close all;
here = fileparts(mfilename('fullpath'));
if isempty(here), here = pwd; end
addpath(here, fullfile(here, '..', 'common'));

%% ---------------- parameters ----------------
Lx = 80; Ly = 40; yI = 20;      % interface between rows 20 and 21
E0 = 0.0; tau = 4; t0 = 12;     % pulse: energy, duration, centre time
xsrc = 20; ysrc = yI - 2;       % source inside B, 2 rows below B's last row
dt = 0.1; Tend = 54;
tsnap = [6 12 22 38 54];
cases = struct('name', {'dC1','dC2','dC0'}, 'uA', {1, 1, 4}, 'uB', {3, -1, 3});

%% ---------------- bulk Chern numbers (Fukui-Hatsugai-Suzuki) ----------------
uvals = unique([cases.uA cases.uB]);
Cval = arrayfun(@(u) qwz_chern(u, 40), uvals);
Cof = @(u) Cval(uvals == u);
fprintf('Bulk Chern number of the lower band:\n');
for k = 1:numel(uvals), fprintf('  u = %+g  ->  C = %+d\n', uvals(k), Cval(k)); end

summary = {};
for c = 1:numel(cases)
  cs = cases(c);
  umap = cs.uB*ones(Lx, Ly);  umap(:, yI+1:end) = cs.uA;
  H = qwz_realspace(umap, true);
  N = size(H, 1);
  s = zeros(N, 1);
  s(2*((ysrc-1)*Lx + xsrc - 1) + 1) = 1;            % orbital 1 of site (xsrc, ysrc)
  drive = @(t) exp(-(t - t0).^2/(2*tau^2)) .* exp(-1i*E0*t);

  % Crank-Nicolson: (I + i dt/2 H) psi_{n+1} = (I - i dt/2 H) psi_n - i dt s(t_{n+1/2})
  Ap = speye(N) + 1i*dt/2*H;  Am = speye(N) - 1i*dt/2*H;
  [L, U, P, Q] = lu(Ap);
  psi = zeros(N, 1);
  frames = {}; tframes = []; snaps = cell(1, numel(tsnap)); psnaps = snaps;
  for n = 1:round(Tend/dt)
    psi = Q*(U\(L\(P*(Am*psi - 1i*dt*s*drive((n - 0.5)*dt)))));
    t = n*dt;
    if mod(n, 10) == 0, frames{end+1} = psi; tframes(end+1) = t; end %#ok<SAGROW>
    k = find(abs(tsnap - t) < dt/2);
    if ~isempty(k), snaps{k} = sheet_density(psi, Lx, Ly); psnaps{k} = psi; end
  end

  % ---- numbers: where is the weight at the end, and which way did it go ----
  rho = snaps{end}; tot = sum(rho(:));
  fracI = sum(sum(rho(:, yI-1:yI+2)))/tot;
  % direction: circular centroid of the interface weight at t = 22 and at the end
  ang = @(r) angle(sum(sum(r(:, yI-1:yI+2), 2) .* exp(2i*pi*(1:Lx)'/Lx)));
  shift = mod(ang(rho) - ang(snaps{3}) + pi, 2*pi) - pi;       % radians around the cylinder
  vel = shift*Lx/(2*pi)/(tsnap(end) - tsnap(3));                % sites per unit time, signed
  % weight behind the source (x < xsrc) at t = 22, before anything can wrap around
  r3 = snaps{3}; pr = sum(r3(:, yI-1:yI+2), 2);
  back = sum(pr(xsrc-15:xsrc-3))/max(sum(pr), eps);
  line = sprintf(['%s: C_A=%+d, C_B=%+d | weight left after pulse %.2e | on interface %.0f%% | ' ...
      'packet velocity %+.2f sites per unit time | weight behind source %.1f%%'], ...
      cs.name, Cof(cs.uA), Cof(cs.uB), tot, 100*fracI, vel, 100*back);
  fprintf('%s\n', line); summary{end+1} = line; %#ok<SAGROW>

  % ---- drawing ----
  dC = Cof(cs.uA) - Cof(cs.uB);
  ttl = sprintf('A (top): u = %g, C = %+d     B (bottom): u = %g, C = %+d     Chern difference = %d', ...
                cs.uA, Cof(cs.uA), cs.uB, Cof(cs.uB), abs(dC));
  topmask = false(Lx, Ly); topmask(:, yI+1:end) = true;
  save(fullfile(here, ['qwz_sheet_' cs.name '.mat']), 'snaps', 'psnaps', 'tsnap', 'umap', 'tot', 'Lx', 'Ly', 'yI', 'xsrc', 'ysrc', 'ttl', 'frames', 'tframes');


end
% figures (they read the .mat files, so they can be re-made without re-running the time stepping)
for c = 1:numel(cases)
  S = load(fullfile(here, ['qwz_sheet_' cases(c).name '.mat']));
  plot_sheet_snapshots(here, cases(c).name, S.ttl);
  make_sheet_gif(here, cases(c).name);
end
fid = fopen(fullfile(here, 'qwz_sheet_summary.txt'), 'w');
fprintf(fid, '%s\n', summary{:}); fclose(fid);
