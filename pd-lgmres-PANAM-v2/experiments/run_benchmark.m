function results = run_benchmark(cfg)
% RUN_BENCHMARK Execute methods in the original order, without preconditioning.
% Solver output contract: [x, lastcycle, time_seconds, logres].
data = load(cfg.data_file);
assert(isfield(data, 'A') && isfield(data, 'b'), 'Data must contain A and b.');
A = data.A; b = data.b;
assert(size(A,1) == size(A,2), 'A must be square.');
assert(size(b,1) == size(A,1) && size(b,2) == 1, 'b must be a column vector.');
assert(norm(b) > 0, 'Original solvers require a nonzero right-hand side.');
assert(cfg.itermax >= 3 && cfg.itermax == fix(cfg.itermax), 'itermax must be an integer >= 3.');
assert(isfinite(cfg.tolerance) && cfg.tolerance > 0, 'Tolerance must be positive.');
if ~isempty(cfg.seed), rng(cfg.seed); end
results = struct([]);
for k = 1:size(cfg.methods,1)
    name = cfg.methods{k,1};
    m = cfg.methods{k,2}; l = cfg.methods{k,3}; d = cfg.methods{k,4};
    switch name
        case 'gmres_m'
            args = {m, cfg.itermax, cfg.tolerance};
        case 'lgmres'
            args = {m, l, cfg.itermax, cfg.tolerance};
        case 'GMRES_E'
            args = {m, d, cfg.itermax, cfg.tolerance};
        case 'LGMRES_E_v2'
            args = {m, l, d, cfg.itermax, cfg.tolerance};
        case 'Adaptive_PD_lgmres_e'
            args = {cfg.itermax, cfg.alpha, cfg.delta, m, d, l, cfg.epsilon, cfg.tolerance};
        case 'Adaptive_lgmres_e_switch'
            args = {m, l, d, cfg.itermax, cfg.epsilon, cfg.tolerance};
        case 'PD_GMRES_m_1'
            args = {m, cfg.alpha, cfg.delta, cfg.itermax, cfg.tolerance};
        case {'PD_ALGMRES', 'PD_LGMRES'}
            args = {m, l, cfg.alpha, cfg.delta, cfg.itermax, cfg.tolerance};
        otherwise
            error('Unknown solver: %s', name);
    end
    fprintf('Running %s ...\n', name);
    initial_rng = rng;
    [x, lastcycle, time_seconds, logres] = feval(name, A, b, args{:});
    results(k).name = name;
    results(k).parameters = struct('m', m, 'l', l, 'd', d);
    results(k).arguments = args;
    results(k).initial_rng = initial_rng;
    results(k).x = x;
    results(k).lastcycle = lastcycle;
    results(k).time_seconds = time_seconds;
    results(k).logres = logres;
    % Diagnostic only: never used to change the solver's stopping condition.
    results(k).true_relative_residual = norm(b - A*x) / norm(b);
end
end
