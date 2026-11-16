%% MODEL COSMOGENIC NUCLIDES IN CORE AND TRANSECT SAMPLES USING AN ICE-SURFACE HISTORY
%
% Tests explicit ice-surface histories against both:
%
%   1. bedrock core / depth-profile samples; and
%   2. surface / transect samples such as boulders, cobbles or ideally
%      bedrock surfaces.
%
% This script applies the same Monte Carlo ice-surface histories to both
% datasets. A scenario is most robust if it is consistent with both the depth
% profile and the surface/transect samples.
% The model driver is ice-surface elevation through time. Exposure/burial and
% cover depth are derived from:
%
%   cover depth = max(0, ice-surface elevation - sample/site elevation)
%
% IceSurface is intended for physically coupled ice-surface histories,
% including:
%
%   ice_history_mode = 'linear_thinning'
%   ice_history_mode = 'multistage_piecewise'
%   ice_history_mode = 'cyclic_curve'
%   ice_history_mode = 'imported'
%
% User-facing times are in ka before present. Internally, ice-surface
% histories and the forward model use years before present.
%
% Part of the iceHIST model suite,
% by Richard Selwyn Jones, Monash University
%
%
%% Initialise model workspace

clear % Start fresh
addpath(genpath(pwd))


%% Model inputs (USER ACTION REQUIRED)

core_input_name = 'exampleCoreData_101426'; % USER ACTION REQUIRED: Set core/depth-profile sample-data .xlsx name, without file extension

transect_input_name = 'exampleTransectData_101426'; % USER ACTION REQUIRED: Set transect/surface sample-data .xlsx name, without file extension
    % The transect input data should include a "position" column. For
    % vertical transects this should be sample elevation, or height relative
    % to the modern ice surface, in metres.

scaling_model = 'LSDn'; % USER ACTION REQUIRED: Set scaling model
    % Options: 'St', 'Lm', 'LSD' or 'LSDn'.

prod_max_depth = 500; % OPTIONAL USER MODIFICATION: Provide maximum depth (m) if considering production at large depths (e.g. for subglacial erosion)
    % Leave as default for most runs; increase depth if the model gives the
    % error "Prodz called for depth greater than maxdepth."

rock_density = 2.7; % OPTIONAL USER MODIFICATION: Rock density (g cm^-3) used only for max-depth conversion before get_pars.m
    % Individual sample densities from the data file are still used for
    % depth-to-mass-depth conversion.


% Optional production-rate overrides
production_rates = []; % OPTIONAL USER MODIFICATION: Leave empty to use default CRONUScalc/global calibration production rates
    % To use project-, site- or lab-specific production rates, provide a
    % structure with fields such as:
    % production_rates.PsBe = 4.09;  % 10Be reference production rate
    % production_rates.PsC  = 12.1;  % 14C reference production rate
    % production_rates.PsAl = 28.5;  % 26Al reference production rate
    % production_rates.source = 'description of production-rate source';
    % See apply_production_rate_overrides.m for accepted field aliases.


% Nuclides to model
inputsMC.nuclides = ["10Be","14C","26Al"]; % USER ACTION REQUIRED: Set nuclides to model
    % Options: "10Be", "14C", "26Al", or any combination.
    % Nuclides absent from the input data are ignored or returned as NaN.


% Model-fit / acceptance options
inputsMC.acceptance_mode = 'reduced_chi2'; % OPTIONAL USER MODIFICATION: 'sigma_box', 'chi2', 'reduced_chi2' or 'likelihood'
inputsMC.sigma_level = 1; % OPTIONAL USER MODIFICATION: Number of analytical sigmas used for sigma_box acceptance
inputsMC.combine_mode = 'all'; % OPTIONAL USER MODIFICATION: 'all', 'any' or 'any2' observations must pass for formal accepted_* fields


% Optional inherited / initial nuclide concentrations
inputsMC.initial_inventory_mode = 'zero'; % OPTIONAL USER MODIFICATION: 'zero' or 'sampled'
inputsMC.inheritance10_bnds = []; % OPTIONAL USER MODIFICATION: inherited 10Be at model start, atoms g^-1
inputsMC.inheritance14_bnds = []; % OPTIONAL USER MODIFICATION: inherited 14C at model start, atoms g^-1
inputsMC.inheritance26_bnds = []; % OPTIONAL USER MODIFICATION: inherited 26Al at model start, atoms g^-1
    % If inheritance bounds are provided, the model samples an initial
    % inventory for each scenario and decays it from model start to present.


% Ice-surface-history type
inputsMC.ice_history_mode = 'imported'; % USER ACTION REQUIRED: 'linear_thinning', 'multistage_piecewise', 'cyclic_curve' or 'imported'
    % 'linear_thinning'      = one linear lowering of the ice surface.
    % 'multistage_piecewise' = user-defined sequence of linear/constant
    %                          stages, defined from youngest to oldest.
    % 'cyclic_curve'         = analytical cyclic ice-surface curve.
    % 'imported'             = user-supplied ice-surface history or ensemble.


% Common ice-surface settings
inputsMC.start_time_bnds = [20 100]; % USER ACTION REQUIRED: Model start-time bounds (ka before present)
    % For imported histories, leave empty to use each imported record's full
    % time range, or provide bounds to sample/extract shorter windows.

inputsMC.present_ice_surface_m = 0; % USER ACTION REQUIRED: Ice-surface elevation at present/collection (m)
    % Must use the same vertical datum as the sample elevations/positions in
    % the input data. For relative histories, present ice surface is usually
    % 0 m.

inputsMC.site_elevation_m = []; % OPTIONAL USER MODIFICATION: Core-site elevation in same datum as the ice-surface history (m)
    % Leave empty to infer the core-site elevation from the input data
    % elevation/position fields. Provide a value here only if you want to
    % override the input-data elevation.

inputsMC.transect_type = 'vertical'; % 'vertical' for elevation transects
    % 'horizontal' (margin-distance) transects are not modelled here
    % because margin position alone does not define ice-cover thickness.

inputsMC.sample_positions_m = []; % OPTIONAL USER MODIFICATION: Override transect sample positions/elevations (m)
    % Leave empty to use the input data position/elevation field. Provide a
    % vector here only if the position column should be overridden.

inputsMC.sample_height_m = []; % OPTIONAL USER MODIFICATION: sample height above ground/snow surface (m)
    % Useful for erratic boulders/cobbles if snow cover should be reduced by
    % sample height. Leave empty to use zero height.

inputsMC.consistency_rule = 'all'; % USER ACTION REQUIRED for transect results: 'all', 'any2' or 'any'
    % Combined consistency requires the scenario to be consistent with both
    % available datasets for each nuclide.

inputsMC.min_ice_surface_m = 0; % OPTIONAL USER MODIFICATION: Minimum allowed ice-surface elevation (m)
inputsMC.max_ice_surface_m = Inf; % OPTIONAL USER MODIFICATION: Maximum allowed ice-surface elevation (m)

inputsMC.duration_policy = 'truncate_oldest'; % OPTIONAL USER MODIFICATION for multistage_piecewise: 'truncate_oldest' or 'error'
    % Stages are defined youngest-to-oldest. If sampled stage durations are
    % longer than the sampled start time, 'truncate_oldest' preserves the
    % youngest/recent stages and trims the oldest stage(s).


% Linear-thinning inputs
inputsMC.thinning_rate_bnds = [1 20]; % USER ACTION REQUIRED for ice_history_mode = 'linear_thinning': thinning-rate bounds (m ka^-1)
inputsMC.thinning_end_bnds = [0 20]; % USER ACTION REQUIRED for ice_history_mode = 'linear_thinning': time when thinning ends (ka before present)
inputsMC.initial_ice_surface_m = 250; % USER ACTION REQUIRED for ice_history_mode = 'linear_thinning': initial/highstand ice-surface elevation (m)
inputsMC.final_ice_surface_m = 0; % USER ACTION REQUIRED for ice_history_mode = 'linear_thinning': final/present ice-surface elevation (m)
    % Optional alternative: sample the initial surface rather than fixing it.
    % inputsMC.initial_ice_surface_bnds = [100 500]; % m


% Multistage piecewise inputs
% IMPORTANT: stages are defined from youngest to oldest.
% The example below is:
%   youngest thinning -> older thickening -> oldest constant/highstand stage
inputsMC.stages = struct([]);

inputsMC.stages(1).type = 'thinning'; % USER ACTION REQUIRED: youngest stage type: 'thinning', 'thickening' or 'constant'
inputsMC.stages(1).duration_bnds = [1 5]; % USER ACTION REQUIRED: stage duration bounds (ka)
inputsMC.stages(1).rate_bnds = [5 30]; % USER ACTION REQUIRED for thinning/thickening: surface-change rate bounds (m ka^-1)

inputsMC.stages(2).type = 'thickening'; % USER ACTION REQUIRED: next older stage
inputsMC.stages(2).duration_bnds = [1 5]; % ka
inputsMC.stages(2).rate_bnds = [5 30]; % m ka^-1

inputsMC.stages(3).type = 'constant'; % USER ACTION REQUIRED: oldest/background stage
inputsMC.stages(3).duration_bnds = [10 50]; % ka
    % For a constant stage, no rate_bnds or delta_bnds are required.
    % Add or remove stages as needed. For thinning/thickening stages, specify
    % either rate_bnds (m ka^-1) or delta_bnds (m change across stage).


% Cyclic-curve inputs
inputsMC.curve_type = 'raised_cosine'; % USER ACTION REQUIRED for ice_history_mode = 'cyclic_curve': 'raised_cosine', 'cosine', 'sine' or 'sawtooth'
inputsMC.baseline_bnds = [0 200]; % USER ACTION REQUIRED for cyclic_curve: baseline ice-surface elevation bounds (m)
inputsMC.amplitude_bnds = [50 500]; % USER ACTION REQUIRED for cyclic_curve: amplitude bounds (m)
inputsMC.period_bnds = [20 100]; % USER ACTION REQUIRED for cyclic_curve: cycle-period bounds (ka)
inputsMC.phase_bnds = [0 1]; % OPTIONAL USER MODIFICATION for cyclic_curve: phase bounds as fraction of one cycle


% Imported ice-surface inputs
imported_history_name = 'exampleIceSurfaceEnsemble'; % USER ACTION REQUIRED for ice_history_mode = 'imported': .mat file containing imported ice-surface history or ensemble
    % The .mat file should contain one of:
    %   imported_ice_surface, ice_surface, ice_surface_history, or
    %   ice_surface_ensemble.
    %
    % Each imported history should contain either:
    %   data(:,1) = time yr BP, data(:,2) = ice-surface elevation m
    % or:
    %   time and ice_surface_m fields.
    %
    % The ice-surface elevation must use the same datum as site_elevation_m.

inputsMC.imported_sampling = 'sequential'; % OPTIONAL USER MODIFICATION for imported mode: 'sequential' or 'random'
inputsMC.imported_oldest_policy = 'error'; % OPTIONAL USER MODIFICATION for imported mode: 'error' or 'extend'
inputsMC.imported_youngest_policy = 'extend'; % OPTIONAL USER MODIFICATION for imported mode: 'extend' or 'error'


% Optional snow and erosion
inputsMC.snow_depth_bnds = []; % OPTIONAL USER MODIFICATION: Snow depth during exposed intervals (m); leave empty for no snow shielding

inputsMC.subaerial_erosion_bnds = []; % OPTIONAL USER MODIFICATION: Subaerial erosion-rate bounds (mm ka^-1); leave empty for no subaerial erosion
inputsMC.subglacial_erosion_bnds = []; % OPTIONAL USER MODIFICATION: Subglacial erosion-rate bounds (mm ka^-1); leave empty for no subglacial erosion
    % Erosion inputs are converted internally to g cm^-2 yr^-1 using the rock density.

inputsMC.time_dependent_scaling = true; % OPTIONAL USER MODIFICATION: true = use interval-midpoint time-dependent scaling; false = present/current scaling only


% Numerical controls
model_interval = 1000; % USER ACTION REQUIRED: Model interval (yr); use 1000 for screening, 100 or 10 for sensitivity/final checks
MC_iterations = 50; % USER ACTION REQUIRED: Number of Monte Carlo iterations
plotfig = false; % OPTIONAL USER MODIFICATION: Plot live model iterations? Large runs are faster with this set to false.

% Random-number generator
rng('shuffle','twister') % OPTIONAL USER MODIFICATION: different Monte Carlo sample each run
% rng(123,'twister')     % OPTIONAL USER MODIFICATION: reproducible testing/debugging run


% Output options
results_dir = 'Results'; % OPTIONAL USER MODIFICATION: Folder for model results and figures
save_mode = 'compact'; % OPTIONAL USER MODIFICATION: 'compact' or 'full'
    % 'compact' removes large CRONUScalc parameter structures from saved
    % results. Use 'full' only for debugging.

save_figures = true; % OPTIONAL USER MODIFICATION: Save post-processing figures to results_dir?


%% Get measured nuclide data

core_data = get_data_101426(core_input_name);
core_data = get_pars(core_data,scaling_model,prod_max_depth .* 100 .* rock_density,production_rates);

transect_data = get_data_101426(transect_input_name);
transect_data = get_pars(transect_data,scaling_model,prod_max_depth .* 100 .* rock_density,production_rates);


%% Load imported ice-surface history, if requested

if strcmpi(inputsMC.ice_history_mode,'imported')

    if isempty(imported_history_name)
        error('ice_history_mode = imported requires imported_history_name.');
    end

    imported_file = load(imported_history_name);
    inputsMC.imported_ice_surface = get_imported_history_from_file(imported_file);

end


%% Optional check of one ice-surface history

% % Uncomment this block to inspect a representative ice-surface history
% % before the Monte Carlo run.
% 
% core_site_elevation_m = infer_core_site_elevation_for_plot(core_data,inputsMC);
% transect_sample_positions_m = infer_transect_positions_for_plot(transect_data,inputsMC);
% test_inputs = inputsMC;
% test_inputs = make_representative_ice_inputs(test_inputs);
% test_sample_elevations = [core_site_elevation_m, transect_sample_positions_m(:)'];
% test_ice = make_ice_surface_history(test_inputs,1,model_interval, ...
%     'sample_elevation_m',test_sample_elevations);
% plot_ice_surface_history(test_ice,'sample_elevation_m',test_sample_elevations);


%% Run Monte Carlo model

MC_results = run_icesurface(["core","transect"],core_data,transect_data,inputsMC,model_interval,MC_iterations,plotfig);

% Report the best-fitting scenario and separate consistency/acceptance counts
print_mc_bestfit(MC_results);


%% Save results

input_names.core = core_input_name;
input_names.transect = transect_input_name;
save_info = save_icesurface_results(MC_results,input_names,results_dir,save_mode);


%% Process results

save_name = 'MC_example-coreTransect_iceSurface_bestfits'; % OPTIONAL USER MODIFICATION: Set base figure save name

close all % Close any existing figures in the workspace

if save_figures
    figure_save_name = save_name;
else
    figure_save_name = '';
end


% Plot all scenarios where the predicted concentrations are consistent with measurements
consistentField_toPlot = 'bestfits_combined.consistent_1014'; % USER ACTION REQUIRED: Specify consistent results field to plot
    % (see MC_results.bestfits_combined) - e.g. consistent_1014, consistent_1026,
    % consistent_N10, consistent_N14, consistent_N26
consistent_plot = plot_consistent_scenarios(MC_results,consistentField_toPlot,figure_save_name,results_dir);


% Plot histograms of the parameters
consistentField_toPlot = 'bestfits_combined.consistent_1014'; % USER ACTION REQUIRED: Specify consistent results field to plot
    % (see MC_results.bestfits_combined) - e.g. consistent_1014, consistent_1026,
    % consistent_N10, consistent_N14, consistent_N26
hist_plot = plot_parameter_histograms(MC_results,consistentField_toPlot,figure_save_name,results_dir);


% Plot IceSurface-specific diagnostic summaries
diagnostic_plot = plot_icesurface_diagnostics(MC_results,consistentField_toPlot,figure_save_name,results_dir);


% Plot measured with predicted core concentrations
consistentField_toPlot = 'bestfits_combined.consistent_1014'; % USER ACTION REQUIRED: Specify consistent results field to plot
max_scenarios_toPlot = 500; % USER ACTION REQUIRED: Maximum number of grey MC scenario lines to plot; use [] for all scenarios
y_axis_mode = 'same'; % USER ACTION REQUIRED for core plot: 'same' or 'independent'
core_conc_plot = plot_concs_measWithPred(MC_results,consistentField_toPlot,max_scenarios_toPlot,y_axis_mode,[figure_save_name '_core'],results_dir);


% Plot measured with predicted transect/surface concentrations
consistentField_toPlot = 'bestfits_combined.consistent_1014'; % USER ACTION REQUIRED: Specify consistent results field to plot
max_scenarios_toPlot = 500; % USER ACTION REQUIRED: Maximum number of grey MC scenario lines to plot; use [] for all scenarios
transect_axis_mode = 'auto'; % USER ACTION REQUIRED for transect plot: 'auto', 'vertical' or 'horizontal'
transect_conc_plot = plot_transect_concs_measWithPred(MC_results,consistentField_toPlot,max_scenarios_toPlot,transect_axis_mode,[figure_save_name '_transect'],results_dir);
