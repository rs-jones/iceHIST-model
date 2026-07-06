%% MODEL COSMOGENIC NUCLIDES USING RANDOM-WALK MCMC
%
% Runs random-walk MCMC versions of the iceHIST cosmogenic-nuclide
% ice-history models.
%
% This script is intended for refining and sampling parameter space after a
% suitable scenario family, data type, parameter bounds and physical
% assumptions have first been explored with the Monte Carlo front-end
% scripts.
%
% Supported MCMC examples include:
%
%   OneStage
%     onestage_core_constant
%     onestage_transect_constant
%     onestage_core_transect_constant
%     onestage_core_linear_thinning
%     onestage_transect_linear_thinning
%     onestage_core_transect_linear_thinning
%
%   IceSurface
%     icesurface_core_linear_thinning
%     icesurface_transect_linear_thinning
%     icesurface_core_transect_linear_thinning
%     icesurface_core_multistage
%     icesurface_transect_multistage
%     icesurface_core_transect_multistage
%     icesurface_core_cyclic
%     icesurface_transect_cyclic
%     icesurface_core_transect_cyclic
%
%   TimeSeries
%     timeseries_core_threshold
%     timeseries_transect_threshold
%     timeseries_core_transect_threshold
%
%   DynamicPeriods
%     periods_core_dynamic
%     periods_transect_dynamic
%     periods_core_transect_dynamic
%
% Imported IceSurface ensembles are evaluated separately with:
%
%   Model_icesurface_imported_ensemble_weights.m
%
% User-facing times and durations in scenario presets are given in ka before
% present. Internally, the model engines and forward model use years before
% present.
%
% Part of the iceHIST model suite,
% by Richard Selwyn Jones, Monash University
%
%
%% Initialise model workspace

clear % Start fresh
close all
clc

addpath(genpath(pwd))
rehash


%% MCMC example selection and run settings (USER ACTION REQUIRED)

mcmc_example = 'onestage_core_constant'; % USER ACTION REQUIRED: Select one example from the supported list above

mcmc_run_preset = 'screening'; % USER ACTION REQUIRED: 'screening', 'inference' or 'custom'
    % 'screening' = short run for checking setup, acceptance and traces
    % 'inference' = longer run suitable as a starting point for final results
    % 'custom'    = use the example defaults plus any manual overrides below

% Optional manual overrides, applied after the preset.
% Leave as struct() for standard screening/inference behaviour.
%
% Examples:
%   custom_mcmc_options.n_chains = 4;
%   custom_mcmc_options.n_steps = 20000;
%   custom_mcmc_options.burnin = 5000;
%   custom_mcmc_options.proposal_fraction = 0.02;
custom_mcmc_options = struct(); % OPTIONAL USER MODIFICATION: MCMC option overrides


%% Input data and production-rate settings (USER ACTION REQUIRED)

measured_data_dir = 'Measured_datasets'; % OPTIONAL USER MODIFICATION: Folder containing measured-data .xlsx files

core_input_name = fullfile(measured_data_dir,'exampleCoreData_101426'); % USER ACTION REQUIRED: Core/depth-profile .xlsx file, without extension if in current path
transect_input_name = fullfile(measured_data_dir,'exampleTransectData_101426'); % USER ACTION REQUIRED: Transect/surface-sample .xlsx file, without extension if in current path

scaling_model = 'LSDn'; % USER ACTION REQUIRED: Scaling model - 'ST','LM','LSD','LSDn'
rock_density = 2.7; % OPTIONAL USER MODIFICATION: Rock density, g cm^-3
prod_max_depth = 100; % OPTIONAL USER MODIFICATION: Maximum production calculation depth, m
production_rates = []; % OPTIONAL USER MODIFICATION: Leave empty to use default CRONUScalc/global calibration production rates

model_interval = 1000; % USER ACTION REQUIRED: Model interval used in calculations - 10, 100 or 1000 years


%% Output and reproducibility settings (USER ACTION REQUIRED)

results_dir = 'Results'; % OPTIONAL USER MODIFICATION: Folder for saved .mat results and diagnostic figures
save_results = true; % OPTIONAL USER MODIFICATION: Save MCMC results to results_dir?
save_figures = true; % OPTIONAL USER MODIFICATION: Save diagnostic figures to results_dir?

rng_seed = 123; % OPTIONAL USER MODIFICATION: Numeric seed for reproducible runs, or 'shuffle' for randomised runs


%% Configure selected MCMC example

[model_family,data_type,inputsMC,mcmc_options,save_name] = configure_mcmc_example(mcmc_example);

mcmc_options = apply_mcmc_run_preset(mcmc_options,mcmc_run_preset);
mcmc_options = apply_option_overrides(mcmc_options,custom_mcmc_options);

validate_mcmc_frontend_settings(model_interval,mcmc_options);

internal_scaling_model = translate_scaling_model_for_model(scaling_model);

inputsMC.rock_density = rock_density;

if ~exist(results_dir,'dir')
    mkdir(results_dir);
end

if isstring(rng_seed)
    rng_seed = char(rng_seed);
end

if isnumeric(rng_seed)
    rng(rng_seed,'twister')
elseif ischar(rng_seed) && strcmpi(rng_seed,'shuffle')
    rng('shuffle','twister')
else
    error('rng_seed must be numeric or the text value ''shuffle''.')
end

assert_mcmc_frontend_dependencies();

print_mcmc_setup_summary(mcmc_example,model_family,data_type,mcmc_run_preset, ...
    save_name,mcmc_options,scaling_model,internal_scaling_model);


%% Load measured nuclide data and production parameters

switch lower(data_type)

    case 'core'

        core_data = get_data_101426(core_input_name);
        core_data = get_pars(core_data,internal_scaling_model,prod_max_depth .* 100 .* rock_density,production_rates);

        model_data = core_data;

    case 'transect'

        transect_data = get_data_101426(transect_input_name);
        transect_data = get_pars(transect_data,internal_scaling_model,prod_max_depth .* 100 .* rock_density,production_rates);

        model_data = transect_data;

    case {'core_transect','core+transect'}

        core_data = get_data_101426(core_input_name);
        core_data = get_pars(core_data,internal_scaling_model,prod_max_depth .* 100 .* rock_density,production_rates);

        transect_data = get_data_101426(transect_input_name);
        transect_data = get_pars(transect_data,internal_scaling_model,prod_max_depth .* 100 .* rock_density,production_rates);

        model_data.core = core_data;
        model_data.transect = transect_data;

    otherwise

        error('Unsupported MCMC data_type: %s',char(data_type))

end


%% Load TimeSeries driver if required

if strcmpi(model_family,'timeseries')

    if ~(isfield(inputsMC,'driver') && isstruct(inputsMC.driver) && isfield(inputsMC.driver,'time_series'))

        if isfield(inputsMC,'driver_name') && ~isempty(inputsMC.driver_name)
            driver_name = inputsMC.driver_name;
        else
            driver_name = 'PD09_ice_vol.mat';
            inputsMC.driver_name = driver_name;
        end

        driver_path = resolve_timeseries_driver_path(driver_name);

        driver_file = load(driver_path);
        if ~isfield(driver_file,'time_series')
            error('The time-series driver .mat file must contain a structure named time_series.')
        end

        inputsMC.driver.time_series = driver_file.time_series;

    end

    if isfield(inputsMC,'data_use') && ~isempty(inputsMC.data_use)
        inputsMC.driver.data_use = inputsMC.data_use;
    elseif ~isfield(inputsMC.driver,'data_use') || isempty(inputsMC.driver.data_use)
        inputsMC.driver.data_use = 'normal';
    end

end


%% Run MCMC

MCMC_results = run_mcmc(model_family,data_type,model_data,inputsMC,model_interval,mcmc_options);


%% Summarise diagnostics

mcmc_guidance = interpret_mcmc_results(MCMC_results,true);


%% Save and plot outputs

if save_results
    save_info = save_mcmc_results(MCMC_results,save_name,results_dir);
end

if save_figures
    diag_fig = plot_mcmc_diagnostics(MCMC_results,save_name,results_dir);
else
    diag_fig = plot_mcmc_diagnostics(MCMC_results);
end

if strcmpi(model_family,'icesurface')
    if save_figures
        icesurface_post_plot = plot_icesurface_mcmc_posteriors(MCMC_results,save_name,results_dir);
    else
        icesurface_post_plot = plot_icesurface_mcmc_posteriors(MCMC_results);
    end
end
