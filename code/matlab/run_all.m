function run_all(include_slow)
% run_all  Regenerate every MATLAB figure used in the paper.
%   run_all        theory figures, sheet and YIG solves, rate-equation analysis
%   run_all(true)  also the optional extras: Chern numerical check and the
%                  L-L curve fit (re_fit_LL.m, about 10 min)
% Each script writes its PNGs next to itself. The scripts call `clear`, so
% the job list is kept in root appdata rather than in local variables.
if nargin < 1, include_slow = false; end
root = fileparts(mfilename('fullpath'));
jobs = { ...
  '05_qhe/qhe_figures.m', ...
  '02_ssh/ssh_figures.m', ...
  '02_ssh/ssh_bulk_edge.m', ...
  '03_chern/chern_figures.m', ...
  '03_chern/homotopy_figure.m', ...
  '03_chern/path_homotopy_munkres_style.m', ...
  '04_photonic/photonic_geometry.m', ...
  '01_qwz_sheet/qwz_sheet_demo.m', ...
  '01_qwz_sheet/qwz_interface_bands.m', ...
  '06_yig_fdfd/yig_edge_fdfd.m', ...
  '07_rate_eq/rate_eq_analysis.m'};
if include_slow
  jobs = [jobs, {'03_chern/chern_numerical_check.m', '07_rate_eq/re_fit_LL.m'}];
end
setappdata(0, 'run_all_jobs', fullfile(root, jobs));
setappdata(0, 'run_all_next', 1);
while getappdata(0, 'run_all_next') <= numel(getappdata(0, 'run_all_jobs'))
  run_all_step();
end
rmappdata(0, 'run_all_jobs'); rmappdata(0, 'run_all_next');
fprintf('run_all: done\n');
end

function run_all_step()
jobs = getappdata(0, 'run_all_jobs'); k = getappdata(0, 'run_all_next');
setappdata(0, 'run_all_next', k + 1);
fprintf('\n=== [%d/%d] %s\n', k, numel(jobs), jobs{k});
run(jobs{k});
close all;
end
