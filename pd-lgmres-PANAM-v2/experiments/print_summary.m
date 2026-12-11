function print_summary(results)
% lastcycle retains the original convention, including the initial residual.
fprintf('\n%-27s %12s %12s %15s\n', 'Method', 'lastcycle', 'Time (s)', 'True rel. res.');
for k = 1:numel(results)
    q = results(k);
    fprintf('%-27s %12d %12.6g %15.6e\n', q.name, q.lastcycle, ...
            q.time_seconds, q.true_relative_residual);
end
end
