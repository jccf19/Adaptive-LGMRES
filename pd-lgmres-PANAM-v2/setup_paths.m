function root = setup_paths()
% SETUP_PATHS Add only production folders; never add legacy recursively.
root = fileparts(mfilename('fullpath'));
folders = {'config', 'experiments', 'visualization', 'tests', ...
           fullfile('src','solvers'), fullfile('src','control')};
for k = 1:numel(folders)
    addpath(fullfile(root, folders{k}), '-begin');
end
end
