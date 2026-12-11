function fig = plot_results(results, cfg)
% PLOT_RESULTS Plot original logres arrays without changing index conventions.
styles = {'b-', 'r-', 'k-', 'c-', 'm-+', 'm-.', 'm-*', 'g-', 'g-+'};
fig = figure(); hold on;
labels = cell(1, numel(results));
for k = 1:numel(results)
    q = results(k); p = q.parameters;
    semilogy(1:numel(q.logres), q.logres(:), styles{mod(k-1,numel(styles))+1});
    labels{k} = sprintf('%s [m=%d,l=%d,d=%d]; t=%.4g s; lastcycle=%d', ...
        q.name, p.m, p.l, p.d, q.time_seconds, q.lastcycle);
end
set(gca, 'yscale', 'log');
[~, title_text] = fileparts(cfg.data_file);
title(title_text, 'Interpreter', 'none');
xlabel('Residual-history index (1 = initial residual)');
ylabel('Relative residual reported by solver');
legend(labels, 'Location', 'northeast', 'Interpreter', 'none');
grid on; hold off;
end
