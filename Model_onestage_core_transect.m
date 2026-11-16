%% MODEL COSMOGENIC NUCLIDES IN CORE AND TRANSECT SAMPLES USING A SIMPLE ONE-STAGE HISTORY
%
% Tests simple exposure/burial histories against both:
%
%   1. bedrock core / depth-profile samples; and
%   2. surface / transect samples such as boulders, cobbles or ideally
%      bedrock surfaces.
%
% This script applies the same Monte Carlo scenario parameters to both
% datasets. That is important scientifically: a scenario is most robust if it
% is consistent with both the depth profile and the surface/transect samples.
%
% In this implementation, the transect is assumed to be vertical/elevation-
% based for the 'linear thinning' mode:
%
%   transect_type = 'vertical'
%       The input-data "position" field is treated as sample elevation or
%       height relative to a common ice-surface datum. In the linear-
%       thinning mode, cover depth is calculated as:
%
%           cover depth = max(0, ice-surface elevation - sample position)
%
% A horizontal transect mode could use "position" as distance from a
% modern ice margin, but that cannot be applied as a control on ice cover
% thickness.
%
% User-facing times and durations are given in ka before present. Internally,
% one_stage_logical.m, linear_ice_surface_history.m and the forward model use
% years before present.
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

prod_max_depth = 100; % OPTIONAL USER MODIFICATION: Provide maximum depth (m) if considering production at large depths (e.g. for subglacial erosion)
    % Leave as default for most runs; increase depth if the model gives the
    % error "Prodz called for depth greater than maxdepth."

rock_density = 2.7; % OPTIONAL USER MODIFICATION: Rock density (g cm^-3) used only for max-depth conversion before get_pars.m
    % Individual sample densities from each data file are still used for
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
    % Nuclides absent from either input dataset are ignored or returned as
    % NaN. Combined consistency uses whichever datasets contain that nuclide.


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


% One-stage scenario type
inputsMC.cover_mode = 'linear_thinning'; % USER ACTION REQUIRED: 'constant' or 'linear_thinning'
    % 'constant'        = core and transect samples share one simple
    %                     exposure/burial history with constant cover depth
    %                     during buried intervals.
    % 'linear_thinning' = a linear ice-surface history is used. For the
    %                     core, cover depends on site_elevation_m. For the
    %                     transect, each sample can have a different cover
    %                     history depending on its position/elevation.

inputsMC.final_state = 'exposed'; % USER ACTION REQUIRED for cover_mode = 'constant': 'exposed' or 'buried'
    % For cover_mode = 'constant':
    %   'exposed' = older burial -> recent exposure, suitable for samples
    %               collected ice/snow-free.
    %   'buried'  = older exposure -> recent burial, suitable for samples
    %               collected under ice/snow.
    %
    % For cover_mode = 'linear_thinning', present-day exposure/burial is
    % controlled by the final ice surface relative to sample elevation. This
    % field is retained for output consistency.

inputsMC.transect_type = 'vertical'; % USER ACTION REQUIRED: 'vertical' for elevation transects
    % 'vertical'   = position is elevation/height in metres relative to the
    %                ice-surface datum.
    % 'horizontal' = position is distance in kilometres relative to the
    %                ice margin. This is not implemented for the 
    %                'linear_thinning' mode.


% Timing parameters
inputsMC.start_time_bnds = [20 100]; % USER ACTION REQUIRED: Model start-time bounds (ka before present)

inputsMC.final_duration_bnds = [1 20]; % USER ACTION REQUIRED for cover_mode = 'constant': duration of final state (ka)
    % If final_state = 'exposed', this is the recent exposure duration.
    % If final_state = 'buried', this is the recent burial duration.
    % The remaining duration from start_time to present is assigned to the
    % older state.


% Constant-cover parameters
inputsMC.cover_depth_bnds = [250 250]; % USER ACTION REQUIRED for cover_mode = 'constant': cover depth bounds during buried intervals (m)

inputsMC.cover_type = 'ice'; % USER ACTION REQUIRED for cover_mode = 'constant': 'ice', 'snow' or 'rock'
    % Density values used internally:
    %   ice  = 0.917 g cm^-3
    %   snow = 0.270 g cm^-3
    %   rock = rock_density


% Linear-thinning parameters
inputsMC.thinning_rate_bnds = [1 20]; % USER ACTION REQUIRED for cover_mode = 'linear_thinning': thinning-rate bounds (m ka^-1)

inputsMC.thinning_end_bnds = [0 20]; % USER ACTION REQUIRED for cover_mode = 'linear_thinning': time when thinning ends (ka before present)
    % Values near 0 mean thinning continues until close to present.

inputsMC.initial_ice_surface_m = 250; % USER ACTION REQUIRED for cover_mode = 'linear_thinning': initial/highstand ice surface elevation (m)
    % Must use the same vertical datum as:
    %   - inputsMC.site_elevation_m for the core; and
    %   - transect_data.position for the transect.

inputsMC.site_elevation_m = 0; % USER ACTION REQUIRED for cover_mode = 'linear_thinning': core-site elevation in same datum as ice surface (m)

inputsMC.final_ice_surface_m = 0; % USER ACTION REQUIRED for cover_mode = 'linear_thinning': final/present ice surface elevation in same datum (m)

% Optional advanced alternative for cover_mode = 'linear_thinning':
% sample initial/highstand ice surface rather than using a fixed value.
% inputsMC.initial_ice_surface_bnds = [100 500]; % m


% Transect/sample options
inputsMC.consistency_rule = 'all'; % USER ACTION REQUIRED for transect results: 'all', 'any2' or 'any'
    % 'all'  = all measured transect samples for a nuclide must be consistent.
    % 'any2' = at least two transect samples must be consistent.
    % 'any'  = at least one transect sample must be consistent.
    %
    % Core consistency retains the same permissive rule used in the reference
    % core model. Combined consistency requires the scenario to be consistent
    % with both available datasets for each nuclide.

inputsMC.sample_height_m = []; % OPTIONAL USER MODIFICATION: sample height above ground/snow surface (m)
    % Useful for erratic boulders/cobbles if snow cover should be reduced by
    % sample height. Leave empty to use zero height.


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

results_dir = 'Results'; % OPTIONAL USER MODIFICATION: Folder for saved .mat results and post-processing figures
save_mode = 'compact'; % OPTIONAL USER MODIFICATION: 'compact' saves smaller files; 'full' keeps complete sample/production structures
save_figures = true; % OPTIONAL USER MODIFICATION: Save post-processing figures to results_dir? Set false to only display figures.

% Random-number generator
rng('shuffle','twister') % OPTIONAL USER MODIFICATION: different Monte Carlo sample each run
% rng(123,'twister')     % OPTIONAL USER MODIFICATION: reproducible testing/debugging run


%% Get measured nuclide data

core_data = get_data_101426(core_input_name);
core_data = get_pars(core_data,scaling_model,prod_max_depth .* 100 .* rock_density,production_rates);

transect_data = get_data_101426(transect_input_name);
transect_data = get_pars(transect_data,scaling_model,prod_max_depth .* 100 .* rock_density,production_rates);


%% Optional check of linear ice-surface history

% % Uncomment this block to inspect a representative linear thinning history
% % before running the Monte Carlo model. The red dashed line shows a typical
% % transect position/elevation.
% 
% test_position_m = median(transect_data.position,'omitnan');
% 
% test_ice = linear_ice_surface_history( ...
%     mean(inputsMC.start_time_bnds) .* 1000, ...
%     mean(inputsMC.thinning_rate_bnds), ...
%     mean(inputsMC.thinning_end_bnds) .* 1000, ...
%     inputsMC.initial_ice_surface_m, ...
%     model_interval, ...
%     'sample_elevation_m',test_position_m, ...
%     'final_ice_surface_m',inputsMC.final_ice_surface_m);
% 
% ice_plot.fig = figure;
% ice_plot.ts_a = subplot(2,1,1);
% 
% ice_time_ka = fliplr(test_ice.time) ./ 1000;
% ice_surface_plot = fliplr(test_ice.ice_surface_m);
% plot(ice_plot.ts_a,ice_time_ka,ice_surface_plot,'k-','LineWidth',1.5); hold(ice_plot.ts_a,'on')
% yline(ice_plot.ts_a,test_position_m,'r--')
% xlim(ice_plot.ts_a,[0 max(test_ice.time)./1000])
% ylabel(ice_plot.ts_a,'Elevation / height (m)')
% title(ice_plot.ts_a,'Linear ice-surface thinning diagnostic')
% grid(ice_plot.ts_a,'on')
% 
% ice_plot.EB_a = subplot(2,1,2);
% plot_ExpBur(test_ice.exposed_or_not,ice_plot);
% 
% xlim(ice_plot.ts_a,[0 max(test_ice.time)./1000])
% xlim(ice_plot.EB_a,[0 max(test_ice.time)./1000])
% linkaxes([ice_plot.ts_a ice_plot.EB_a],'x');


%% Run Monte Carlo model

MC_results = run_onestage(["core","transect"], ...
                          core_data,transect_data, ...
                          inputsMC,model_interval,MC_iterations,plotfig);

% Report the best-fitting scenario and separate consistency/acceptance counts
print_mc_bestfit(MC_results);


%% Save results

input_names.core = core_input_name;
input_names.transect = transect_input_name;
save_info = save_onestage_results(MC_results,input_names,results_dir,save_mode);


%% Process results

save_name = 'MC_example-core-transect_oneStage_bestfits'; % OPTIONAL USER MODIFICATION: Set base save name for post-processing figures
    % Figures are saved by the plotting functions themselves when
    % save_figures = true. They are saved to results_dir, matching the .mat
    % results file location.

close all % Close any existing figures in the workspace

if save_figures
    figure_save_name = save_name;
else
    figure_save_name = '';
end


% Plot all scenarios where the predicted concentrations are consistent with both core and transect measurements
consistentField_toPlot = 'bestfits_combined.consistent_1014'; % USER ACTION REQUIRED: Specify combined consistency field to plot
    % (see MC_results.bestfits_combined) - e.g. consistent_1014, consistent_1026,
    % consistent_N10, consistent_N14, consistent_N26
consistent_plot = plot_consistent_scenarios(MC_results,consistentField_toPlot,figure_save_name,results_dir);


% Plot histograms of the parameters
consistentField_toPlot = 'bestfits_combined.consistent_1014'; % USER ACTION REQUIRED: Specify consistency field to plot
hist_plot = plot_parameter_histograms(MC_results,consistentField_toPlot,figure_save_name,results_dir);


% Plot measured with predicted core concentrations, highlighting scenarios consistent with both datasets
consistentField_toPlot_core = 'bestfits_combined.consistent_1014'; % USER ACTION REQUIRED: Specify combined consistency field to highlight
    % To inspect core-only consistency, use 'bestfits_core.consistent_1014'.
max_scenarios_toPlot = 500; % USER ACTION REQUIRED: Maximum number of grey MC scenario lines to plot; use [] for all scenarios
y_axis_mode = 'same'; % USER ACTION REQUIRED: 'same' or 'independent'
core_conc_plot = plot_concs_measWithPred(MC_results,consistentField_toPlot_core,max_scenarios_toPlot,y_axis_mode,figure_save_name,results_dir);


% Plot measured with predicted transect concentrations, highlighting scenarios consistent with both datasets
consistentField_toPlot_transect = 'bestfits_combined.consistent_1014'; % USER ACTION REQUIRED: Specify combined consistency field to highlight
    % To inspect transect-only consistency, use 'bestfits_transect.consistent_1014'.
transect_axis_mode = 'auto'; % USER ACTION REQUIRED: 'auto', 'vertical' or 'horizontal'
    % 'vertical'   = concentration on x-axis, position/elevation on y-axis
    % 'horizontal' = position/distance on x-axis, concentration on y-axis
    % 'auto'       = use MC_results.bestfits_transect.transect_type_global
transect_conc_plot = plot_transect_concs_measWithPred(MC_results,consistentField_toPlot_transect,max_scenarios_toPlot,transect_axis_mode,figure_save_name,results_dir);
