root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
addpath(fullfile(root, 'Accelerators'), fullfile(root, 'Functions'), ...
    fullfile(root, 'Experiments', 'Paper_Results'));
results = paper_results.run_table('convection', 1e-6);
