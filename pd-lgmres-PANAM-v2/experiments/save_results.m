function output_directory = save_results(results, cfg)
% SAVE_RESULTS Preserve solutions, complete histories, parameters and metadata.
if ~exist(cfg.output_root, 'dir'), mkdir(cfg.output_root); end
output_directory = tempname(cfg.output_root);
mkdir(output_directory);
metadata.octave_version = version;
metadata.computer = computer;
metadata.created_at = datestr(now, 31);
save(fullfile(output_directory, 'results.mat'), 'results', 'cfg', 'metadata', '-v7');
fid = fopen(fullfile(output_directory, 'summary.csv'), 'w');
assert(fid >= 0, 'Could not create summary.csv');
cleanup = onCleanup(@() fclose(fid));
fprintf(fid, 'method,m,l,d,lastcycle,time_seconds,true_relative_residual\n');
for k = 1:numel(results)
    q = results(k); p = q.parameters;
    fprintf(fid, '%s,%d,%d,%d,%d,%.17g,%.17g\n', q.name, p.m, p.l, p.d, ...
            q.lastcycle, q.time_seconds, q.true_relative_residual);
end
end
