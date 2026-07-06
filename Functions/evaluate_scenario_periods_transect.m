%
% scenario_result = evaluate_scenario_periods_transect(sample_data_transect,model_inputs,scenario_params,model_interval)
%
% Evaluates one explicit DynamicPeriods transect scenario for the
% MCMC layer. This is the single-scenario analogue of one row from:
%
%   run_periods("transect",...)
%
% CURRENT SCOPE
%
%   model_family = periods / DynamicPeriods
%   data_type    = transect/surface
%
% scenario_params is a struct with fields such as:
%   start_time_ka
%   period_duration_ka
%   initial_exposure_duration_ka
%   snow_depth_m
%   subaerial_erosion_mmka
%   subglacial_erosion_mmka
%   burial_fraction
%   inheritance10 / inheritance14 / inheritance26
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function scenario_result = evaluate_scenario_periods_transect(sample_data_transect,model_inputs,scenario_params,model_interval)

  if nargin < 4 || isempty(model_interval)
      model_interval = 1000;
  end

  if nargin < 3 || isempty(scenario_params)
      error('scenario_params is required.');
  end

  if ~isfield(model_inputs,'nuclides') || isempty(model_inputs.nuclides)
      model_inputs.nuclides = ["10Be","14C","26Al"];
  end

  if ~isfield(model_inputs,'expo_mids') || isempty(model_inputs.expo_mids)
      error('DynamicPeriods transect MCMC requires model_inputs.expo_mids.');
  end

  % Prepare data only if the caller supplied the full sample_data structure
  if iscell(sample_data_transect)
      transect_data = sample_data_transect;
  else
      transect_data = prepare_model_data_for_forward(sample_data_transect,model_inputs.nuclides);
  end

  % Build the one-scenario model input structure expected by periods_transect.m
  inputs = model_inputs;
  inputs.suppress_progress = true;

  if ~isfield(inputs,'mids_type') || isempty(inputs.mids_type)
      inputs.mids_type = 'exposure';
  end

  if ~strcmpi(inputs.mids_type,'exposure') && ~strcmpi(inputs.mids_type,'burial')
      error('DynamicPeriods MCMC requires mids_type = ''exposure'' or ''burial''.');
  end

  if ~isfield(inputs,'transect_type') || isempty(inputs.transect_type)
      inputs.transect_type = 'vertical';
  end
  if ~isfield(inputs,'consistency_rule') || isempty(inputs.consistency_rule)
      inputs.consistency_rule = 'all';
  end

  inputs.density_snow = get_field_default(model_inputs,'density_snow',0.27);
  inputs.density_ice = get_field_default(model_inputs,'density_ice',0.917);
  inputs.ice_cover_depth_m = get_field_default(model_inputs,'ice_cover_depth_m',250);

  if isfield(model_inputs,'rock_density') && ~isempty(model_inputs.rock_density)
      inputs.rock_density = model_inputs.rock_density;
  else
      inputs.rock_density = infer_rock_density_from_data(transect_data);
  end
  inputs.transect_density = get_field_default(model_inputs,'transect_density',inputs.rock_density);

  % run_periods.m calculates recent_exp from recent_expo_sample before
  % calling periods_transect.m. The MCMC evaluator uses recent_exp directly if
  % it has already been supplied; otherwise it defaults to no forced recent
  % exposure period.
  if ~isfield(inputs,'recent_exp') || isempty(inputs.recent_exp)
      inputs.recent_exp = [];
  end
  if ~isfield(inputs,'recent_expo_sample')
      inputs.recent_expo_sample = [];
  end

  % Required shared DynamicPeriods parameters
  if isfield(scenario_params,'start_time_ka')
      inputs.rand_start_t = scenario_params.start_time_ka;
  else
      error('DynamicPeriods scenario_params.start_time_ka is required.');
  end

  if isfield(scenario_params,'period_duration_ka')
      inputs.rand_expo_duration = scenario_params.period_duration_ka;
  elseif isfield(scenario_params,'expo_duration_ka')
      inputs.rand_expo_duration = scenario_params.expo_duration_ka;
  elseif isfield(scenario_params,'exposure_duration_ka')
      inputs.rand_expo_duration = scenario_params.exposure_duration_ka;
  else
      error('DynamicPeriods scenario_params.period_duration_ka is required.');
  end

  % Optional initial exposure duration at model start
  if isfield(scenario_params,'initial_exposure_duration_ka')
      inputs.rand_startexpo = scenario_params.initial_exposure_duration_ka;
  elseif isfield(scenario_params,'startexpo_duration_ka')
      inputs.rand_startexpo = scenario_params.startexpo_duration_ka;
  elseif isfield(scenario_params,'startexpo_ka')
      inputs.rand_startexpo = scenario_params.startexpo_ka;
  end

  % Optional shared cover/erosion/inheritance parameters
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

  % Optional DynamicPeriods transect burial-fraction parameter. This mirrors
  % run_periods.m: the sampled scalar is scaled by sample position to create
  % sample_burial_fracs for periods_transect.m. If the user supplies a scalar
  % rand_burialfrac directly, periods_transect.m still supports that fallback.
  if isfield(scenario_params,'burial_fraction')
      inputs.rand_burialfrac = scenario_params.burial_fraction;
      sample_positions = get_sample_positions_from_data(transect_data);
      pos_scaled = rescale_positions(sample_positions);
      inputs.sample_burial_fracs = inputs.rand_burialfrac .* pos_scaled;
  elseif isfield(scenario_params,'burial_frac')
      inputs.rand_burialfrac = scenario_params.burial_frac;
      sample_positions = get_sample_positions_from_data(transect_data);
      pos_scaled = rescale_positions(sample_positions);
      inputs.sample_burial_fracs = inputs.rand_burialfrac .* pos_scaled;
  end

  if ~isfield(inputs,'initial_inventory_mode') || isempty(inputs.initial_inventory_mode)
      inputs.initial_inventory_mode = 'zero';
  end

  % Forward-model options. DynamicPeriods histories have time-varying
  % exposure/burial state; full interval resolution is used only if requested
  % by the standard fm_options logic.
  if isfield(model_inputs,'time_dependent_scaling') && ~isempty(model_inputs.time_dependent_scaling)
      inputs.time_dependent_scaling = logical(model_inputs.time_dependent_scaling);
  else
      inputs.time_dependent_scaling = false;
  end

  if isfield(model_inputs,'time_dependent_cover') && ~isempty(model_inputs.time_dependent_cover)
      inputs.time_dependent_cover = logical(model_inputs.time_dependent_cover);
  else
      inputs.time_dependent_cover = false;
  end

  if isfield(model_inputs,'time_dependent_erosion') && ~isempty(model_inputs.time_dependent_erosion)
      inputs.time_dependent_erosion = logical(model_inputs.time_dependent_erosion);
  else
      inputs.time_dependent_erosion = false;
  end

  if exist('infer_fm_options','file') == 2
      inputs.fm_options = infer_fm_options(inputs);
  else
      inputs.fm_options = struct();
      inputs.fm_options.time_dependent_scaling = inputs.time_dependent_scaling;
      inputs.fm_options.time_dependent_cover = inputs.time_dependent_cover;
      inputs.fm_options.time_dependent_erosion = inputs.time_dependent_erosion;
      inputs.fm_options.use_full_intervals = inputs.time_dependent_scaling || ...
          inputs.time_dependent_cover || inputs.time_dependent_erosion;
  end

  % Evaluate the single scenario
  bestfits_transect = periods_transect(transect_data,inputs,model_interval,1,[]);

  scenario_result = struct();
  scenario_result.model_family = 'periods';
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
      rho = mean(dens,'omitnan');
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


function sample_positions = get_sample_positions_from_data(data)

  sample_positions = NaN(1,numel(data));

  for i = 1:numel(data)
      if isfield(data{i},'position') && ~isempty(data{i}.position)
          sample_positions(i) = data{i}.position;
      elseif isfield(data{i},'rel_position') && ~isempty(data{i}.rel_position)
          sample_positions(i) = data{i}.rel_position;
      elseif isfield(data{i},'elevation') && ~isempty(data{i}.elevation)
          sample_positions(i) = data{i}.elevation;
      elseif isfield(data{i},'elev') && ~isempty(data{i}.elev)
          sample_positions(i) = data{i}.elev;
      elseif isfield(data{i},'site_elevation_m') && ~isempty(data{i}.site_elevation_m)
          sample_positions(i) = data{i}.site_elevation_m;
      end
  end

  if any(isnan(sample_positions))
      sample_positions = 1:numel(data);
  end

end


function pos_scaled = rescale_positions(sample_positions)

  sample_positions = sample_positions(:)';

  if numel(unique(sample_positions)) <= 1
      pos_scaled = zeros(size(sample_positions));
  else
      pos_scaled = (sample_positions - min(sample_positions)) ./ ...
          (max(sample_positions) - min(sample_positions));
  end

end
