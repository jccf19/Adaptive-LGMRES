function cfg = default_config()
% DEFAULT_CONFIG Parameters used by the original PANAM master script.
root = fileparts(fileparts(mfilename('fullpath')));
cfg.data_file = fullfile(root, 'data', 'flow_benchmark_2d_case_1_Kf1e+08.mat');
cfg.output_root = fullfile(root, 'results');
cfg.itermax = 1000;
cfg.tolerance = 1e-9;
cfg.alpha = 2;
cfg.delta = 0.8;
cfg.epsilon = 0.01;
cfg.make_plot = true;
% Empty preserves the caller's random state, as in the original master.
% Set an integer to record a reproducible initial state when needed.
cfg.seed = [];
% Columns: solver name, m, l, d. Zero denotes an unused parameter.
cfg.methods = {'gmres_m',30,0,0; 'lgmres',28,2,0; 'PD_GMRES_m_1',30,0,0; 'PD_LGMRES',28,2,0};
end
