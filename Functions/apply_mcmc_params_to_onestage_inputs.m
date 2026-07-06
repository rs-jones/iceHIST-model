%
% inputs = apply_mcmc_params_to_onestage_inputs(model_inputs,scenario_params)
%
% Applies one MCMC parameter struct to a OneStage model-input structure.
% This helper is shared by the OneStage core, transect and core+transect
% single-scenario evaluators.
%
% Supported OneStage cover modes:
%   'constant'
%   'linear_thinning'
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function inputs = apply_mcmc_params_to_onestage_inputs(model_inputs,scenario_params)

  if nargin < 2 || isempty(scenario_params)
      scenario_params = struct();
  end

  inputs = model_inputs;

  if ~isfield(inputs,'cover_mode') || isempty(inputs.cover_mode)
      inputs.cover_mode = 'constant';
  end

  inputs.cover_mode = normalise_cover_mode_local(inputs.cover_mode);
  inputs.suppress_progress = true;

  if ~isfield(inputs,'final_state') || isempty(inputs.final_state)
      inputs.final_state = 'exposed';
  end

  if isfield(scenario_params,'start_time_ka')
      inputs.rand_start_t = scenario_params.start_time_ka;
  end

  if isfield(scenario_params,'final_duration_ka')
      inputs.rand_final_duration = scenario_params.final_duration_ka;
  end

  if isfield(scenario_params,'exposure_duration_ka')
      inputs.rand_exposure_duration = scenario_params.exposure_duration_ka;
  end

  if isfield(scenario_params,'burial_duration_ka')
      inputs.rand_burial_duration = scenario_params.burial_duration_ka;
  end

  if isfield(scenario_params,'cover_depth_m')
      inputs.rand_cover_depth = scenario_params.cover_depth_m;
  end

  if isfield(scenario_params,'thinning_rate_mka')
      inputs.rand_thinning_rate = scenario_params.thinning_rate_mka;
      inputs.rand_thinning_rate_mka = scenario_params.thinning_rate_mka;
  end

  if isfield(scenario_params,'thinning_end_ka')
      inputs.rand_thinning_end = scenario_params.thinning_end_ka;
      inputs.rand_thinning_end_ka = scenario_params.thinning_end_ka;
  end

  if isfield(scenario_params,'initial_ice_surface_m')
      inputs.rand_initial_ice_surface = scenario_params.initial_ice_surface_m;
      inputs.rand_initial_ice_surface_m = scenario_params.initial_ice_surface_m;
  end

  if strcmpi(inputs.cover_mode,'linear_thinning')
      if ~isfield(inputs,'final_ice_surface_m') || isempty(inputs.final_ice_surface_m)
          inputs.final_ice_surface_m = 0;
      end
  end

  inputs = apply_common_params_local(inputs,scenario_params);

  if ~isfield(inputs,'initial_inventory_mode') || isempty(inputs.initial_inventory_mode)
      inputs.initial_inventory_mode = 'zero';
  end

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%% Local helpers %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function mode = normalise_cover_mode_local(mode)

  if isstring(mode)
      mode = char(mode);
  elseif iscell(mode)
      mode = mode{1};
  end

  mode = lower(strtrim(mode));

  switch mode
      case {'constant','constant_cover','constant-cover'}
          mode = 'constant';
      case {'linear','linear_thinning','linear-thinning','linear thinning','thinning'}
          mode = 'linear_thinning';
      otherwise
          error('Unsupported OneStage cover_mode "%s". Use constant or linear_thinning.',mode);
  end

end


function inputs = apply_common_params_local(inputs,scenario_params)

  if isfield(scenario_params,'snow_depth_m')
      inputs.rand_snow_depth = scenario_params.snow_depth_m;
  end

  if isfield(scenario_params,'subaerial_erosion_mmka')
      inputs.rand_subaerial_ero = scenario_params.subaerial_erosion_mmka;
  end

  if isfield(scenario_params,'subglacial_erosion_mmka')
      inputs.rand_subglacial_ero = scenario_params.subglacial_erosion_mmka;
  end

  if isfield(scenario_params,'inheritance10')
      inputs.rand_inheritance10 = scenario_params.inheritance10;
  end
  if isfield(scenario_params,'inheritance14')
      inputs.rand_inheritance14 = scenario_params.inheritance14;
  end
  if isfield(scenario_params,'inheritance26')
      inputs.rand_inheritance26 = scenario_params.inheritance26;
  end

end
