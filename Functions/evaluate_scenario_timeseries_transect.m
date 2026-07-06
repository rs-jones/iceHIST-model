%
% scenario_result = evaluate_scenario_timeseries_transect(sample_data_transect,model_inputs,scenario_params,model_interval)
%
% Evaluates one explicit TimeSeries transect/surface scenario for the MCMC
% layer.
%
% CURRENT SCOPE
%
%   model_family = TimeSeries
%   data_type    = transect/surface
%
% The same time-series threshold/start-time history is applied to all
% transect samples. Optional sample-specific burial-fraction scaling remains
% available through model_inputs.sample_frac_buried, matching the MC
% TimeSeries transect engine.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function scenario_result = evaluate_scenario_timeseries_transect(sample_data_transect,model_inputs,scenario_params,model_interval)

  if nargin < 4 || isempty(model_interval)
      model_interval = 1000;
  end

  if nargin < 3 || isempty(scenario_params)
      error('scenario_params is required.');
  end

  if ~isfield(model_inputs,'nuclides') || isempty(model_inputs.nuclides)
      model_inputs.nuclides = ["10Be","14C","26Al"];
  end

  % Prepare data only if the caller supplied the full sample_data structure
  if iscell(sample_data_transect)
      transect_data = sample_data_transect;
  else
      transect_data = prepare_model_data_for_forward(sample_data_transect,model_inputs.nuclides);
  end

  driver = extract_timeseries_driver(model_inputs);

  if isfield(model_inputs,'data_use') && ~isempty(model_inputs.data_use)
      driver.data_use = model_inputs.data_use;
  elseif ~isfield(driver,'data_use') || isempty(driver.data_use)
      if isfield(driver.time_series,'data_use') && ~isempty(driver.time_series.data_use)
          driver.data_use = driver.time_series.data_use;
      else
          driver.data_use = 'normal';
      end
  end

  % Build the one-scenario model input structure expected by timeseries_transect.m
  inputs = model_inputs;
  inputs.suppress_progress = true;

  inputs.density_snow = get_field_default(model_inputs,'density_snow',0.27);
  inputs.density_ice = get_field_default(model_inputs,'density_ice',0.917);
  inputs.ice_cover_depth_m = get_field_default(model_inputs,'ice_cover_depth_m',250);

  if ~isfield(inputs,'transect_type') || isempty(inputs.transect_type)
      inputs.transect_type = 'vertical';
  end
  if ~isfield(inputs,'consistency_rule') || isempty(inputs.consistency_rule)
      inputs.consistency_rule = 'all';
  end

  if isfield(model_inputs,'rock_density') && ~isempty(model_inputs.rock_density)
      inputs.rock_density = model_inputs.rock_density;
  else
      inputs.rock_density = infer_rock_density_from_data(transect_data);
  end

  % Scenario-level threshold/start-time parameters
  if isfield(scenario_params,'threshold_frac')
      inputs.rand_threshold_frac = scenario_params.threshold_frac;
  else
      error('TimeSeries scenario_params.threshold_frac is required.');
  end

  if isfield(scenario_params,'start_time_ka')
      inputs.rand_start_t = scenario_params.start_time_ka;
  else
      error('TimeSeries scenario_params.start_time_ka is required.');
  end

  max_driver_time_yr = max(driver.time_series.data(:,1));
  if scenario_params.start_time_ka .* 1000 > max_driver_time_yr
      error('TimeSeries scenario start_time_ka is older than the time-series driver.');
  end

  % Optional shared parameters.
  if isfield(scenario_params,'frac_buried')
      inputs.rand_frac_buried = scenario_params.frac_buried;
  end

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

  if ~isfield(inputs,'initial_inventory_mode') || isempty(inputs.initial_inventory_mode)
      inputs.initial_inventory_mode = 'zero';
  end

  % Forward-model options. TimeSeries histories have time-varying exposure/
  % burial state. Full interval resolution is required only when the relevant
  % time-dependent options are enabled.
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
  bestfits_transect = timeseries_transect(transect_data,driver,inputs,model_interval,1,[]);

  scenario_result = struct();
  scenario_result.model_family = 'timeseries';
  scenario_result.data_type = 'transect';
  scenario_result.scenario_params = scenario_params;
  scenario_result.driver = driver;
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

function driver = extract_timeseries_driver(model_inputs)

  if isfield(model_inputs,'driver') && isstruct(model_inputs.driver) && isfield(model_inputs.driver,'time_series')
      driver = model_inputs.driver;
  elseif isfield(model_inputs,'time_series') && isstruct(model_inputs.time_series)
      driver = struct();
      driver.time_series = model_inputs.time_series;
  else
      error('TimeSeries MCMC requires model_inputs.driver.time_series or model_inputs.time_series.');
  end

  if ~isfield(driver,'time_series') || ~isfield(driver.time_series,'data')
      error('TimeSeries driver must contain time_series.data.');
  end

end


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
