%% MODEL COSMOGENIC NUCLIDES DOWN-CORE USING A SIMPLE ONE-STAGE HISTORY
%
% Tests simple exposure/burial histories for cosmogenic nuclide
% concentrations in a bedrock core / depth profile.
%
% This is the one-stage equivalent of Model_periods_core.m and
% Model_timeseries_core.m. The main difference is that the exposure/burial
% scenario is deliberately simple:
%
%   cover_mode = 'constant'
%       One transition between exposure and burial. A constant ice/snow/rock
%       cover depth is applied during the buried interval.
%
%   cover_mode = 'linear_thinning'
%       A simple linear ice-surface history is used to calculate
%       time-varying cover depth.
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

input_name = 'exampleCoreData_101426'; % USER ACTION REQUIRED: Set sample-data .xlsx name, without file extension

scaling_model = 'LSDn'; % USER ACTION REQUIRED: Set scaling model
    % Options: 'St', 'Lm', 'LSD' or 'LSDn'.

prod_max_depth = 100; % OPTIONAL USER MODIFICATION: Provide maximum depth (m) if considering production at large depths (e.g. for subglacial erosion)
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


% One-stage scenario type
inputsMC.cover_mode = 'constant'; % USER ACTION REQUIRED: 'constant' or 'linear_thinning'
    % 'constant'        = one transition between exposure and burial, with
    %                     constant cover depth during the buried interval.
    % 'linear_thinning' = linear ice-surface thinning history; cover depth
    %                     varies through time and full model-interval
    %                     resolution is used.

inputsMC.final_state = 'exposed'; % USER ACTION REQUIRED: 'exposed' or 'buried'
    % For cover_mode = 'constant':
    %   'exposed' = older burial -> recent exposure, suitable for samples
    %               collected ice/snow-free.
    %   'buried'  = older exposure -> recent burial, suitable for samples
    %               collected under ice/snow.
    %
    % For cover_mode = 'linear_thinning', present-day exposure/burial is
    % controlled by the final ice surface relative to sample elevation. This
    % field is retained for output consistency.


% Timing parameters
inputsMC.start_time_bnds = [20 100]; % USER ACTION REQUIRED: Model start-time bounds (ka before present)

inputsMC.final_duration_bnds = [1 20]; % USER ACTION REQUIRED for cover_mode = 'constant': duration of final state (ka)
    % If final_state = 'exposed', this is the recent exposure duration.
    % If final_state = 'buried', this is the recent burial duration.
    % The remaining duration from start_time to present is assigned to the
    % older state.
    %
    % Alternative advanced option: replace this with
    % exposure_duration_bnds and burial_duration_bnds to sample both state
    % durations directly.


% Constant-cover parameters
inputsMC.cover_depth_bnds = [250 250]; % USER ACTION REQUIRED for cover_mode = 'constant': cover depth bounds during buried intervals (m)
    % For simple glacial burial, a large ice-cover value such as 250 m is
    % intended to suppress surface production during burial.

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
    % This can be a site-relative height for core-only applications or an
    % absolute elevation/datum for future transect applications.

inputsMC.site_elevation_m = 0; % USER ACTION REQUIRED for cover_mode = 'linear_thinning': sample/site elevation in same datum as ice surface (m)

inputsMC.final_ice_surface_m = 0; % USER ACTION REQUIRED for cover_mode = 'linear_thinning': final/present ice surface elevation in same datum (m)


% Optional snow and erosion
inputsMC.snow_depth_bnds = []; % OPTIONAL USER MODIFICATION: Snow depth during exposed intervals (m); leave empty for no snow shielding

inputsMC.subaerial_erosion_bnds = []; % OPTIONAL USER MODIFICATION: Subaerial erosion-rate bounds (mm ka^-1); leave empty for no subaerial erosion
inputsMC.subglacial_erosion_bnds = []; % OPTIONAL USER MODIFICATION: Subglacial erosion-rate bounds (mm ka^-1); leave empty for no subglacial erosion
    % Erosion inputs are converted internally to g cm^-2 yr^-1 using the rock density.

inputsMC.time_dependent_scaling = true; % OPTIONAL USER MODIFICATION: true = use interval-midpoint time-dependent scaling; false = present/current scaling only


% Numerical controls
model_interval = 1000; % USER ACTION REQUIRED: Model interval (yr); use 1000 for screening, 100 or 10 for sensitivity/final checks
MC_iterations = 5; % USER ACTION REQUIRED: Number of Monte Carlo iterations
plotfig = true; % OPTIONAL USER MODIFICATION: Plot live model iterations? Large runs are faster with this set to false.

results_dir = 'Results'; % OPTIONAL USER MODIFICATION: Folder for saved .mat results and post-processing figures
save_mode = 'compact'; % OPTIONAL USER MODIFICATION: 'compact' saves smaller files; 'full' keeps complete sample/production structures
save_figures = false; % OPTIONAL USER MODIFICATION: Save post-processing figures to results_dir? Set false to only display figures.

% Random-number generator
rng('shuffle','twister') % OPTIONAL USER MODIFICATION: different Monte Carlo sample each run
% rng(123,'twister')     % OPTIONAL USER MODIFICATION: reproducible testing/debugging run


%% Get measured nuclide data

core_data = get_data_101426(input_name);

core_data = get_pars(core_data,scaling_model,prod_max_depth .* 100 .* rock_density,production_rates);


%% Optional check of one-stage history logic

% % Uncomment this block to inspect the simple exposure/burial history before
% % running the Monte Carlo model.
% 
% test_start_ka = mean(inputsMC.start_time_bnds);
% test_final_duration_ka = mean(inputsMC.final_duration_bnds);
% 
% if strcmpi(inputsMC.final_state,'exposed')
%     test_t_exposed_yr = test_final_duration_ka .* 1000;
%     test_t_buried_yr = (test_start_ka - test_final_duration_ka) .* 1000;
% else
%     test_t_exposed_yr = (test_start_ka - test_final_duration_ka) .* 1000;
%     test_t_buried_yr = test_final_duration_ka .* 1000;
% end
% 
% test_history = one_stage_logical(test_t_exposed_yr, ...
%                                  test_t_buried_yr, ...
%                                  inputsMC.final_state, ...
%                                  model_interval);
% 
% test_plot.fig = figure;
% test_plot.ts_a = subplot(2,1,1);
% 
% test_time_ka = fliplr(test_history.time) ./ 1000;
% test_logical = fliplr(double(test_history.logical));
% stairs(test_plot.ts_a,test_time_ka,test_logical,'k-','LineWidth',1.5)
% ylim(test_plot.ts_a,[-0.1 1.1])
% xlim(test_plot.ts_a,[0 max(test_history.time)./1000])
% ylabel(test_plot.ts_a,'Exposed?')
% title(test_plot.ts_a,'One-stage exposure/burial diagnostic')
% grid(test_plot.ts_a,'on')
% 
% test_plot.EB_a = subplot(2,1,2);
% plot_ExpBur(test_history,test_plot);
% 
% xlim(test_plot.ts_a,[0 max(test_history.time)./1000])
% xlim(test_plot.EB_a,[0 max(test_history.time)./1000])
% linkaxes([test_plot.ts_a test_plot.EB_a],'x');


%% Optional check of linear ice-surface history

% % Uncomment this block to inspect a representative linear thinning history
% % before running the Monte Carlo model. The red dashed line shows a typical
% % transect position/elevation.
% 
% test_ice = linear_ice_surface_history( ...
%     mean(inputsMC.start_time_bnds) .* 1000, ...
%     mean(inputsMC.thinning_rate_bnds), ...
%     mean(inputsMC.thinning_end_bnds) .* 1000, ...
%     inputsMC.initial_ice_surface_m, ...
%     model_interval, ...
%     'sample_elevation_m',inputsMC.site_elevation_m, ...
%     'final_ice_surface_m',inputsMC.final_ice_surface_m);
% 
% ice_plot.fig = figure;
% ice_plot.ts_a = subplot(2,1,1);
% 
% ice_time_ka = fliplr(test_ice.time) ./ 1000;
% ice_surface_plot = fliplr(test_ice.ice_surface_m);
% plot(ice_plot.ts_a,ice_time_ka,ice_surface_plot,'k-','LineWidth',1.5); hold(ice_plot.ts_a,'on')
% yline(ice_plot.ts_a,inputsMC.site_elevation_m,'r--')
% xlim(ice_plot.ts_a,[0 max(test_ice.time)./1000])
% ylabel(ice_plot.ts_a,'Ice surface elevation (m)')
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

MC_results = run_onestage("core",core_data,inputsMC,model_interval,MC_iterations,plotfig);

% Report the best-fitting scenario and separate consistency/acceptance counts
print_mc_bestfit(MC_results);


%% Save results

save_info = save_onestage_results(MC_results,input_name,results_dir,save_mode);


%% Process results

save_name = 'MC_example-core_oneStage_bestfits'; % OPTIONAL USER MODIFICATION: Set base save name for post-processing figures
    % Figures are saved by the plotting functions themselves when
    % save_figures = true. They are saved to results_dir, matching the .mat
    % results file location.

close all % Close any existing figures in the workspace

if save_figures
    figure_save_name = save_name;
else
    figure_save_name = '';
end


% Plot all scenarios where the predicted concentrations are consistent with measurements
consistentField_toPlot = 'bestfits_core.consistent_1014'; % USER ACTION REQUIRED: Specify consistency field to plot
    % (see MC_results.bestfits_core) - e.g. consistent_1014, consistent_1026,
    % consistent_N10, consistent_N14, consistent_N26
consistent_plot = plot_consistent_scenarios(MC_results,consistentField_toPlot,figure_save_name,results_dir);


% Plot histograms of the parameters
consistentField_toPlot = 'bestfits_core.consistent_1014'; % USER ACTION REQUIRED: Specify consistency field to plot
hist_plot = plot_parameter_histograms(MC_results,consistentField_toPlot,figure_save_name,results_dir);


% Plot measured with predicted core concentrations
consistentField_toPlot = 'bestfits_core.consistent_1014'; % USER ACTION REQUIRED: Specify consistency field to highlight
max_scenarios_toPlot = 500; % USER ACTION REQUIRED: Maximum number of grey MC scenario lines to plot; use [] for all scenarios
y_axis_mode = 'same'; % USER ACTION REQUIRED: 'same' or 'independent'
conc_plot = plot_concs_measWithPred(MC_results,consistentField_toPlot,max_scenarios_toPlot,y_axis_mode,figure_save_name,results_dir);
