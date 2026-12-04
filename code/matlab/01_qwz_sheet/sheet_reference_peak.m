function pk = sheet_reference_peak(here)
% Reference amplitude shared by all sheet figures: the peak site amplitude of the travelling packet
% at the last snapshot of the Chern-difference-1 case.
S = load(fullfile(here, 'qwz_sheet_dC1.mat'), 'psnaps', 'Lx', 'Ly');
P = reshape(S.psnaps{end}, 2, S.Lx, S.Ly);
pk = max(max(sqrt(sum(abs(P).^2, 1))));
end
