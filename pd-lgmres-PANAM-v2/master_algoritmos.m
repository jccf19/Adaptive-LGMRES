% Main entry point. Run from the repository root in GNU Octave.
% The nine solver implementations and their default parameters are unchanged.
setup_paths();
cfg = default_config();
results = run_benchmark(cfg);
print_summary(results);
output_directory = save_results(results, cfg);
if cfg.make_plot
    plot_results(results, cfg);
end
fprintf('Results saved in: %s\n', output_directory);
