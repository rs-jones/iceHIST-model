%% Fig08_imported_ensemble_weighting.m
% Builds the transect-only imported-ensemble weighting figure.
% Run this script from the PaperFigures folder. The calculation section can be
% rerun independently from the plotting/export section when cached data exist.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Demonstration of the iceHIST model suite.

clear; clc; close all

%% Setup

run_mode = 'publication';   % Use 'quick' for fast checks or 'publication' for manuscript output.
use_cache = true;           % Load cached calculations when available.
force_rerun = false;        % Set true to rebuild the calculation cache.

figure_name = 'Fig08_imported_ensemble_weighting';

script_file = mfilename('fullpath');
script_dir = fileparts(script_file);

candidate_dirs = {script_dir, pwd, fullfile(pwd, 'PaperFigures')};
script_on_path = which([figure_name, '.m']);
if ~isempty(script_on_path)
    candidate_dirs{end+1} = fileparts(script_on_path);
end

script_dir = '';
for ii = 1:numel(candidate_dirs)
    this_dir = candidate_dirs{ii};
    if ~isempty(this_dir) && exist(fullfile(this_dir, 'Helpers', 'paperfig_setup.m'), 'file') == 2
        script_dir = this_dir;
        break
    end
end

if isempty(script_dir)
    error(['Could not locate PaperFigures/Helpers/paperfig_setup.m. ', ...
        'Set the MATLAB Current Folder to Model_v*/PaperFigures, ', ...
        'or run the saved figure script from that folder.']);
end

addpath(fullfile(script_dir, 'Helpers'));
script_file = fullfile(script_dir, [figure_name, '.m']);

paths = paperfig_setup(script_file, figure_name);
settings = paperfig_run_mode_settings(run_mode);
paperfig_apply_graphics_defaults(settings);
data_file = paperfig_cache_file(paths, figure_name, run_mode);
fig_base = fullfile(paths.output_dir, figure_name);

paperfig_require_functions(paperfig_fig08_helper('required_functions'));

run_options = struct();
run_options.n_top_histories = 3;
run_options.max_spaghetti_lines = 20;
run_options.save_model_suite_reference_figure = false;
run_options.use_cached_results = use_cache;
run_options.force_rerun = force_rerun;


%% Calculations

if use_cache && ~force_rerun && exist(data_file, 'file') == 2
    loaded = load(data_file, 'figure_data', 'ensemble_results');
    figure_data = loaded.figure_data;
    ensemble_results = loaded.ensemble_results;
else
    [figure_data, ensemble_results] = paperfig_fig08_helper('build', data_file, run_options);
end

%% Plot and export

if ~exist('figure_data', 'var')
    if exist(data_file, 'file') == 2
        loaded = load(data_file, 'figure_data', 'ensemble_results');
        figure_data = loaded.figure_data;
        ensemble_results = loaded.ensemble_results;
    else
        error('Run the calculation section first, or use an existing cache file.');
    end
end
fig = paperfig_fig08_helper('plot', figure_data, run_options);
paperfig_export(fig, fig_base, settings);
fprintf('Saved %s.png and %s.pdf\n', fig_base, fig_base);
