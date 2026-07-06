%
% scenario_result = evaluate_scenario_icesurface_transect(sample_data_transect,model_inputs,scenario_params,model_interval)
%
% Evaluates one explicit IceSurface transect scenario for the MCMC layer.
%
% Supported ice_history_mode values:
%   'linear_thinning'
%   'multistage_piecewise'
%   'cyclic_curve'
%   'imported' is retained only for deterministic imported-member evaluation.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function scenario_result = evaluate_scenario_icesurface_transect(sample_data_transect,model_inputs,scenario_params,model_interval)

  if nargin < 4 || isempty(model_interval)
      model_interval = 1000;
  end

  if nargin < 3 || isempty(scenario_params)
      error('scenario_params is required.');
  end

  if ~isfield(model_inputs,'nuclides') || isempty(model_inputs.nuclides)
      model_inputs.nuclides = ["10Be","14C","26Al"];
  end

  if iscell(sample_data_transect)
      transect_data = sample_data_transect;
  else
      transect_data = prepare_model_data_for_forward(sample_data_transect,model_inputs.nuclides);
  end

  inputs = apply_mcmc_params_to_icesurface_inputs(model_inputs,scenario_params);

  if ~isfield(inputs,'transect_type') || isempty(inputs.transect_type)
      inputs.transect_type = 'vertical';
  end

  inputs.density_snow = get_field_default(model_inputs,'density_snow',0.27);
  inputs.density_ice = get_field_default(model_inputs,'density_ice',0.917);

  if isfield(model_inputs,'rock_density') && ~isempty(model_inputs.rock_density)
      inputs.rock_density = model_inputs.rock_density;
  else
      inputs.rock_density = infer_rock_density_from_data(transect_data);
  end

  inputs.time_dependent_cover = true;
  inputs.time_dependent_erosion = false;

  if isfield(model_inputs,'time_dependent_scaling') && ~isempty(model_inputs.time_dependent_scaling)
      inputs.time_dependent_scaling = logical(model_inputs.time_dependent_scaling);
  else
      inputs.time_dependent_scaling = false;
  end

  if exist('infer_fm_options','file') == 2
      inputs.fm_options = infer_fm_options(inputs);
  else
      inputs.fm_options = struct();
      inputs.fm_options.time_dependent_scaling = inputs.time_dependent_scaling;
      inputs.fm_options.time_dependent_cover = true;
      inputs.fm_options.time_dependent_erosion = false;
      inputs.fm_options.use_full_intervals = true;
  end

  inputs.fm_options.time_dependent_cover = true;
  inputs.fm_options.time_dependent_erosion = false;
  inputs.fm_options.use_full_intervals = true;

  bestfits_transect = icesurface_transect(transect_data,inputs,model_interval,1,[]);

  scenario_result = struct();
  scenario_result.model_family = 'icesurface';
  scenario_result.data_type = 'transect';
  scenario_result.scenario_params = scenario_params;
  scenario_result.bestfits_transect = bestfits_transect;
  scenario_result.logL_all = get_scalar_field(bestfits_transect,'logL_all',NaN);
  scenario_result.logL_10 = get_scalar_field(bestfits_transect,'logL_10',NaN);
  scenario_result.logL_14 = get_scalar_field(bestfits_transect,'logL_14',NaN);
  scenario_result.logL_26 = get_scalar_field(bestfits_transect,'logL_26',NaN);
  scenario_result.chi2_all = get_scalar_field(bestfits_transect,'chi2_all',NaN);
  scenario_result.rchi2_all = get_scalar_field(bestfits_transect,'rchi2_all',NaN);
  scenario_result.accepted_all = get_scalar_field(bestfits_transect,'accepted_all',false);

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%% Local helpers %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function rho = infer_rock_density_from_data(data)

  dens = [];

  for ii = 1:numel(data)
      if isfield(data{ii},'density') && ~isempty(data{ii}.density)
          dens = [dens, data{ii}.density(:)'];
      end
  end

  dens = dens(~isnan(dens));

  if isempty(dens)
      rho = 2.7;
  else
      rho = median(dens);
  end

end


function value = get_scalar_field(s,field_name,default_value)

  value = default_value;

  if isfield(s,field_name) && ~isempty(s.(field_name))
      value = s.(field_name);
      value = value(1);
  end

end


function value = get_field_default(s,field_name,default_value)

  value = default_value;
  if isstruct(s) && isfield(s,field_name) && ~isempty(s.(field_name))
      value = s.(field_name);
  end

end
