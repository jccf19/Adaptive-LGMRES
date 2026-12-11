function test_regression()
% Full default benchmark twice: original master calls vs. reorganized runner.
% Requires GNU Octave. Time is deliberately excluded from numerical comparison.
root = fileparts(fileparts(mfilename('fullpath')));
saved_path = path; saved_rng = rng;
cleanup = onCleanup(@() restore_state(saved_path, saved_rng));
setup_paths();
cfg = default_config(); cfg.make_plot = false;
legacy_path = fullfile(root, 'legacy', 'original');
addpath(legacy_path, '-begin');
clear gmres_m lgmres GMRES_E LGMRES_E_v2 Adaptive_PD_lgmres_e;
clear Adaptive_lgmres_e_switch PD_GMRES_m_1 PD_ALGMRES PD_LGMRES pdrule;
assert(strcmp(which('gmres_m'), fullfile(legacy_path,'gmres_m.m')));
rng(12345); baseline = original_calls(cfg.data_file);
rmpath(legacy_path);
clear gmres_m lgmres GMRES_E LGMRES_E_v2 Adaptive_PD_lgmres_e;
clear Adaptive_lgmres_e_switch PD_GMRES_m_1 PD_ALGMRES PD_LGMRES pdrule;
assert(strcmp(which('gmres_m'), fullfile(root,'src','solvers','gmres_m.m')));
rng(12345); actual = run_benchmark(cfg);
assert(numel(actual) == numel(baseline));
for k = 1:numel(actual)
    assert(actual(k).lastcycle == baseline(k).lastcycle, ['Cycle count changed: ',actual(k).name]);
    compare_values(actual(k).x, baseline(k).x, [actual(k).name, ': x']);
    compare_values(actual(k).logres, baseline(k).logres, [actual(k).name, ': logres']);
    fprintf('PASS %s\n', actual(k).name);
end
fprintf('PASS: solutions, cycle counts and residual histories for all nine methods.\n');
end

function compare_values(a, b, label)
assert(isequal(size(a),size(b)), ['Size differs: ',label]);
assert(all(isfinite(a(:))) && all(isfinite(b(:))), ['Nonfinite values: ',label]);
assert(all(abs(a(:)-b(:)) <= 1e-14 + 1e-12*abs(b(:))), ['Values differ: ',label]);
end

function restore_state(saved_path, saved_rng)
path(saved_path); rng(saved_rng);
end
