%
% inputs = apply_mcmc_params_to_icesurface_inputs(model_inputs,scenario_params)
%
% Applies one MCMC parameter struct to an IceSurface model-input structure.
% This helper is shared by the IceSurface MCMC evaluators, posterior plotting
% and derived-summary functions.
%
% Supported non-imported IceSurface modes:
%   'linear_thinning'
%   'multistage_piecewise'
%   'cyclic_curve'
%
% Imported histories are still evaluated by likelihood-weighted ensemble
% ranking, but this helper keeps deterministic imported-member evaluation
% available for that workflow.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function inputs = apply_mcmc_params_to_icesurface_inputs(model_inputs,scenario_params)

  if nargin < 2 || isempty(scenario_params)
      scenario_params = struct();
  end

  inputs = model_inputs;

  if ~isfield(inputs,'ice_history_mode') || isempty(inputs.ice_history_mode)
      inputs.ice_history_mode = 'multistage_piecewise';
  end

  inputs.ice_history_mode = normalise_ice_history_mode_local(inputs.ice_history_mode);
  inputs.suppress_progress = true;

  if isfield(scenario_params,'start_time_ka')
      inputs.rand_start_t = scenario_params.start_time_ka;
  end

  if isfield(scenario_params,'present_ice_surface_m')
      inputs.present_ice_surface_m = scenario_params.present_ice_surface_m;
  elseif ~isfield(inputs,'present_ice_surface_m') && isfield(inputs,'final_ice_surface_m')
      inputs.present_ice_surface_m = inputs.final_ice_surface_m;
  end

  switch inputs.ice_history_mode

      case 'linear_thinning'

          if isfield(scenario_params,'thinning_rate_mka')
              inputs.rand_thinning_rate = scenario_params.thinning_rate_mka;
              inputs.rand_thinning_rate_mka = scenario_params.thinning_rate_mka;
          end

          if isfield(scenario_params,'thinning_end_ka')
              inputs.rand_thinning_end = scenario_params.thinning_end_ka;
              inputs.rand_thinning_end_ka = scenario_params.thinning_end_ka;
          end

          if isfield(scenario_params,'initial_ice_surface_m')
              inputs.rand_initial_ice_surface_m = scenario_params.initial_ice_surface_m;
              inputs.rand_initial_ice_surface = scenario_params.initial_ice_surface_m;
          end

          if ~isfield(inputs,'final_ice_surface_m') || isempty(inputs.final_ice_surface_m)
              inputs.final_ice_surface_m = 0;
          end

      case 'multistage_piecewise'

          if ~isfield(inputs,'stages') || isempty(inputs.stages) || ~isstruct(inputs.stages)
              error('IceSurface multistage_piecewise MCMC requires model_inputs.stages.');
          end

          for ss = 1:numel(inputs.stages)

              duration_name = ['stage' num2str(ss) '_duration_ka'];
              rate_name = ['stage' num2str(ss) '_rate_mka'];
              delta_name = ['stage' num2str(ss) '_delta_m'];

              if isfield(scenario_params,duration_name)
                  inputs.stages(ss).rand_duration_ka = scenario_params.(duration_name);
              end

              if isfield(scenario_params,rate_name)
                  inputs.stages(ss).rand_rate_mka = scenario_params.(rate_name);
              end

              if isfield(scenario_params,delta_name)
                  inputs.stages(ss).rand_delta_m = scenario_params.(delta_name);
              end

          end

      case 'cyclic_curve'

          if isfield(scenario_params,'baseline_m')
              inputs.rand_baseline_m = scenario_params.baseline_m;
          end

          if isfield(scenario_params,'amplitude_m')
              inputs.rand_amplitude_m = scenario_params.amplitude_m;
          end

          if isfield(scenario_params,'period_ka')
              inputs.rand_period_ka = scenario_params.period_ka;
          end

          if isfield(scenario_params,'phase')
              inputs.rand_phase = scenario_params.phase;
          end

      case 'imported'

          if isfield(scenario_params,'imported_index')
              inputs.rand_imported_index = scenario_params.imported_index;
          end

  end

  inputs = apply_common_params_local(inputs,scenario_params);

  if ~isfield(inputs,'initial_inventory_mode') || isempty(inputs.initial_inventory_mode)
      inputs.initial_inventory_mode = 'zero';
  end

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%% Local helpers %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function mode = normalise_ice_history_mode_local(mode)

  if isstring(mode)
      mode = char(mode);
  elseif iscell(mode)
      mode = mode{1};
  end

  mode = lower(strtrim(mode));

  switch mode
      case {'linear','linear-thinning','linear thinning','linear_thinning','thinning'}
          mode = 'linear_thinning';
      case {'piecewise','multistage','multistage_piecewise','piecewise_linear'}
          mode = 'multistage_piecewise';
      case {'cyclic','cyclic_curve','curve','periodic'}
          mode = 'cyclic_curve';
      case {'imported','external','ice_model','icesheet_model'}
          mode = 'imported';
      otherwise
          error('Unsupported IceSurface ice_history_mode "%s".',mode);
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
