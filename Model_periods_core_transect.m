%% MODEL COSMOGENIC NUCLIDES IN CORE AND TRANSECT SAMPLES USING DYNAMIC PERIODS
%
% Tests dynamic exposure/burial histories against both:
%
%   1. bedrock core / depth-profile samples; and
%   2. surface / transect samples such as boulders, cobbles or ideally
%      bedrock surfaces.
%
% The DynamicPeriods model uses prescribed mid-points of exposure or burial
% periods. The duration of each period is treated as a floating Monte Carlo
% parameter.
%
% This script applies the same dynamic-periods scenarios to both datasets. A
% scenario is most robust if it is consistent with both the depth profile and
% the surface/transect samples.
%
% User-facing times and durations are given in ka before present. Internally,
% dynamic_periods_logical.m and the forward model use years before present.
%
% Part of the iceHIST model suite,
% by Richard Selwyn Jones, Monash University
%
%
%% Initialise model workspace

clear % Start fresh
addpath(genpath(pwd))


%% Input data and production-rate settings (USER ACTION REQUIRED)

core_input_name = 'exampleCoreData_101426'; % USER ACTION REQUIRED: Name of core/depth-profile .xlsx file, without extension
transect_input_name = 'exampleTransectData_101426'; % USER ACTION REQUIRED: Name of transect/surface .xlsx file, without extension

scaling_model = 'LSDn'; % USER ACTION REQUIRED: Scaling model - 'ST','LM','LSD','LSDn'

model_interval = 1000; % USER ACTION REQUIRED: Model interval used in calculations - 10, 100 or 1000 years

prod_max_depth = 100; % OPTIONAL USER MODIFICATION: Provide maximum depth (m) if considering production at large depths
    % Leave as default for most runs; increase depth if the model gives the
    % error "Prodz called for depth greater than maxdepth."


% Optional production-rate overrides
production_rates = []; % OPTIONAL USER MODIFICATION: Leave empty to use default CRONUScalc/global calibration production rates
    % To use project-, site- or lab-specific production rates, provide a
    % structure with fields such as:
    % production_rates.PsBe = 4.09;  % 10Be reference production rate
    % production_rates.PsC  = 12.1;  % 14C reference production rate
    % production_rates.PsAl = 28.5;  % 26Al reference production rate
    % production_rates.source = 'description of production-rate source';
    % See apply_production_rate_overrides.m for accepted field aliases.


%% Get measured nuclide data

% Load measured nuclide data
core_data = get_data_101426(core_input_name);
transect_data = get_data_101426(transect_input_name);

% Get production-rate and scaling parameters for samples
core_data = get_pars(core_data,scaling_model,prod_max_depth*100*2.7,production_rates);
transect_data = get_pars(transect_data,scaling_model,prod_max_depth*100*2.7,production_rates);


%% Scenario/model settings (USER ACTION REQUIRED)

inputsMC.nuclides = ["10Be","14C"]; % USER ACTION REQUIRED: Specify nuclides to model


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

inputsMC.recent_expo_sample = []; % OPTIONAL USER MODIFICATION: Specify ID of sample to use as the age of most recent exposure period - leave empty to exclude

inputsMC.expo_mids = [4,8,15,22,25,28,33,35,44,53,67,86,92,104,165]; % USER ACTION REQUIRED: Specify mid-points of exposure/burial periods (ka BP)
inputsMC.mids_type = 'exposure'; % USER ACTION REQUIRED: 'exposure' if expo_mids are exposure-period mid-points; 'burial' if they are burial-period mid-points

inputsMC.start_time_bnds = [20 100]; % USER ACTION REQUIRED: Set model start time bounds in ka BP [lower upper]
inputsMC.expo_dur_bnds = [1 15]; % USER ACTION REQUIRED: Set duration bounds of the specified periods in ka [lower upper]

inputsMC.startexpo_bnds = []; % OPTIONAL USER MODIFICATION: Initial exposure duration at model start, in ka [lower upper] - leave empty to exclude
inputsMC.burialfrac_bnds = []; % OPTIONAL USER MODIFICATION: Fraction of nominal exposure periods that may be buried [lower upper]; sample-specific fractions are scaled by transect position

inputsMC.snow_depth_bnds = []; % OPTIONAL USER MODIFICATION: Snow cover depth during exposed intervals, in m [lower upper] - leave empty to exclude
inputsMC.sample_height_m = 0; % OPTIONAL USER MODIFICATION: Transect sample height above ground, in m. For erratics/boulders this reduces effective snow cover.

inputsMC.subaerial_erosion_bnds = []; % OPTIONAL USER MODIFICATION: Subaerial erosion rate in mm/ka [lower upper] - leave empty to exclude
inputsMC.subglacial_erosion_bnds = []; % OPTIONAL USER MODIFICATION: Subglacial erosion rate in mm/ka [lower upper] - leave empty to exclude

inputsMC.ice_cover_depth_m = 250; % OPTIONAL USER MODIFICATION: Ice cover depth during buried intervals, in m. Default 250 m effectively blocks production.

inputsMC.transect_type = 'vertical'; % USER ACTION REQUIRED: 'vertical' or 'horizontal'
inputsMC.consistency_rule = 'all'; % USER ACTION REQUIRED: Transect consistency rule - 'all', 'any2' or 'any'

inputsMC.time_dependent_scaling = true; % USER ACTION REQUIRED: Use time-dependent production scaling (true) or present-day scaling only (false)

MC_iterations = 50; % USER ACTION REQUIRED: Number of Monte Carlo iterations - test with a small number before increasing

plotfig = false; % USER ACTION REQUIRED: Set true to update core figure each model iteration; otherwise false

results_dir = 'Results'; % OPTIONAL USER MODIFICATION: Folder for saved .mat results and post-processing figures
save_mode = 'compact'; % OPTIONAL USER MODIFICATION: 'compact' saves smaller files; 'full' keeps complete sample/production structures
save_figures = true; % OPTIONAL USER MODIFICATION: Save post-processing figures to results_dir? Set false to only display figures.


%% Run Monte Carlo model

close all % Close any existing figures in the workspace

rng('shuffle','twister'); % OPTIONAL USER MODIFICATION: Set randomisation method - 'shuffle' for different run each time, or e.g. rng(123,'twister') for reproducible runs

MC_results = run_periods(["core","transect"],core_data,transect_data,inputsMC,model_interval,MC_iterations,plotfig); % Perform Monte Carlo analysis using shared scenarios

% Report the best-fitting scenario and separate consistency/acceptance counts
print_mc_bestfit(MC_results);

input_names.core = core_input_name;
input_names.transect = transect_input_name;
save_info = save_periods_results(MC_results,input_names,results_dir,save_mode); % Save compact results by default


%% Process results

save_name = 'MC_example-core-transect_dynamicPeriods_bestfits'; % OPTIONAL USER MODIFICATION: Set base save name for post-processing figures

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
