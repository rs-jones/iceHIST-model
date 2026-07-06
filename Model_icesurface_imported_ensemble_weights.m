%% EVALUATE IMPORTED ICE-SURFACE ENSEMBLES WITH LIKELIHOOD WEIGHTS
%
% Evaluates an imported ensemble of ice-surface histories against measured
% cosmogenic nuclide data.
%
% Each imported ice-surface history is treated as a fixed scenario and is
% evaluated once. The resulting likelihoods are converted to relative
% posterior weights, allowing ensemble members to be ranked and summarised.
%
% This script is not an MCMC sampler over a discrete ensemble index. It is
% intended for externally generated ice-sheet model or reconstruction
% ensembles where the candidate histories have already been imported into the
% iceHIST format.
%
% Supported data modes are:
%
%   data_type = 'core'
%       Evaluate the ensemble against a bedrock core / depth profile.
%
%   data_type = 'transect'
%       Evaluate the ensemble against surface / transect samples.
%
%   data_type = 'core_transect'
%       Evaluate the ensemble against both a core and transect dataset.
%
% User-facing times and durations are given in ka before present unless
% otherwise stated. Model intervals are specified in years.
%
% Part of the iceHIST model suite,
% by Richard Selwyn Jones, Monash University
%
%
%% Initialise model workspace

clear
close all

addpath(genpath(pwd))


%% Input data and production-rate settings (USER ACTION REQUIRED)

data_type = 'core_transect'; % USER ACTION REQUIRED: 'core', 'transect', or 'core_transect'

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

model_interval = 1000; % USER ACTION REQUIRED: Model interval used in calculations - 10, 100 or 1000 years

results_dir = 'Results'; % OPTIONAL USER MODIFICATION: Folder for saved .mat results and post-processing figures
save_results = true; % OPTIONAL USER MODIFICATION: Save ensemble results to results_dir?
save_figures = true; % OPTIONAL USER MODIFICATION: Save post-processing figures to results_dir?


%% Imported ice-surface ensemble settings (USER ACTION REQUIRED)

imported_history_file = fullfile('IceSurface_datasets','exampleIceSurfaceEnsemble.mat'); 
    % USER ACTION REQUIRED: Imported ice-surface ensemble .mat file

S = load(imported_history_file);
if isfield(S,'imported_ice_surface')
    imported_ice_surface = S.imported_ice_surface;
elseif isfield(S,'ice_surface_history')
    imported_ice_surface = S.ice_surface_history;
else
    error('Imported history file must contain imported_ice_surface or ice_surface_history.');
end


%% Load measured nuclide data and production parameters

data_type = lower(char(data_type));
data_type = strrep(data_type,'+','_');

switch data_type

    case 'core'

        core_data = get_data_101426(core_input_name);
        core_data = get_pars(core_data,scaling_model,prod_max_depth .* 100 .* rock_density,production_rates);
        model_data = core_data;

    case 'transect'

        transect_data = get_data_101426(transect_input_name);
        transect_data = get_pars(transect_data,scaling_model,prod_max_depth .* 100 .* rock_density,production_rates);
        model_data = transect_data;

    case 'core_transect'

        core_data = get_data_101426(core_input_name);
        core_data = get_pars(core_data,scaling_model,prod_max_depth .* 100 .* rock_density,production_rates);

        transect_data = get_data_101426(transect_input_name);
        transect_data = get_pars(transect_data,scaling_model,prod_max_depth .* 100 .* rock_density,production_rates);

        model_data.core = core_data;
        model_data.transect = transect_data;

    otherwise

        error('data_type must be core, transect, or core_transect.');

end


%% Model and likelihood settings (USER ACTION REQUIRED)

inputsMC = struct();
inputsMC.nuclides = ["10Be","14C","26Al"]; % USER ACTION REQUIRED: Specify nuclides to model

inputsMC.ice_history_mode = 'imported';
inputsMC.imported_ice_surface = imported_ice_surface;

inputsMC.site_elevation_m = []; % OPTIONAL USER MODIFICATION: Site elevation datum override, m; leave empty to use measured-data/default handling
inputsMC.sample_positions_m = []; % OPTIONAL USER MODIFICATION: Sample elevation/position overrides, m; leave empty to use measured-data/default handling
inputsMC.transect_type = 'vertical'; % USER ACTION REQUIRED: Transect geometry, normally 'vertical'

inputsMC.imported_interp_method = 'linear'; % OPTIONAL USER MODIFICATION: Interpolation method for imported histories
inputsMC.imported_youngest_policy = 'extend'; % OPTIONAL USER MODIFICATION: Policy for youngest imported-history endpoint
inputsMC.imported_oldest_policy = 'error'; % OPTIONAL USER MODIFICATION: Policy for histories that do not extend far enough back in time

inputsMC.start_time_ka = []; % OPTIONAL USER MODIFICATION: Force common model start time, ka; leave empty for automatic common-oldest handling

inputsMC.acceptance_mode = 'likelihood'; % OPTIONAL USER MODIFICATION: Fit metric used for ensemble weighting
inputsMC.combine_mode = 'all'; % OPTIONAL USER MODIFICATION: Observation-combination rule for formal accepted_* fields
inputsMC.time_dependent_scaling = true; % USER ACTION REQUIRED: Use time-dependent production scaling (true) or present-day scaling only (false)

inputsMC.initial_inventory_mode = 'zero'; % OPTIONAL USER MODIFICATION: 'zero' or 'sampled'
inputsMC.inheritance10_bnds = []; % OPTIONAL USER MODIFICATION: inherited 10Be at model start, atoms g^-1
inputsMC.inheritance14_bnds = []; % OPTIONAL USER MODIFICATION: inherited 14C at model start, atoms g^-1
inputsMC.inheritance26_bnds = []; % OPTIONAL USER MODIFICATION: inherited 26Al at model start, atoms g^-1

inputsMC.snow_depth_bnds = []; % OPTIONAL USER MODIFICATION: Snow cover depth during exposed intervals, in m [lower upper] - leave empty to exclude
inputsMC.subaerial_erosion_bnds = []; % OPTIONAL USER MODIFICATION: Subaerial erosion rate in mm/ka [lower upper] - leave empty to exclude
inputsMC.subglacial_erosion_bnds = []; % OPTIONAL USER MODIFICATION: Subglacial erosion rate in mm/ka [lower upper] - leave empty to exclude


%% Ensemble evaluation settings (USER ACTION REQUIRED)

eval_options = struct();
eval_options.start_time_policy = 'common_oldest'; % USER ACTION REQUIRED: 'common_oldest' or 'member_oldest'
eval_options.lowstand_threshold_m = 50; % OPTIONAL USER MODIFICATION: Lowstand threshold for ensemble diagnostics, m
eval_options.store_member_results = false; % OPTIONAL USER MODIFICATION: Store full member-level outputs? Can create large files.


%% Run likelihood-weighted ensemble evaluation

ensemble_results = evaluate_imported_icesurface_ensemble( ...
    data_type,model_data,inputsMC,model_interval,eval_options);


%% Summarise ensemble diagnostics

ensemble_guidance = interpret_mcmc_results(ensemble_results,true);


disp(' ')
disp('Top ranked imported histories:')
disp(ensemble_results.ranked_table(1:min(10,height(ensemble_results.ranked_table)), ...
    {'member_index','member_short_name','logL_all','posterior_weight','min_ice_surface_m','lowstand_duration_ka'}))


%% Save and plot outputs

save_name = ['ImportedIceSurfaceEnsemble_' char(data_type)];

if save_results

    if ~exist(results_dir,'dir')
        mkdir(results_dir);
    end

    save(fullfile(results_dir,[save_name '.mat']),'ensemble_results','-v7.3');

end

if save_figures
    plot_imported_icesurface_ensemble_weights(ensemble_results,save_name,results_dir);
else
    plot_imported_icesurface_ensemble_weights(ensemble_results);
end
