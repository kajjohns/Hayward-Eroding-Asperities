%% Run the complete Hayward Fault eroding-asperity workflow
% This convenience script sets up the fault geometry, runs the simulation,
% saves the results, and optionally creates the overview plots.

project_root = fileparts(mfilename('fullpath'));
run(fullfile(project_root, 'setup_fault_geometry.m'));
run(fullfile(project_root, 'run_Hayward_propagation.m'));

% Set to true to create the overview figures automatically.
make_plots = false;
if make_plots
    run(fullfile(project_root, 'plot_creep_rates.m'));
end

% Set to true to create figures generated for the manusript automatically.
make_manuscript_figs = true;
if make_manuscript_figs
    run(fullfile(project_root, 'plot_manuscript_figs.m'));
end

