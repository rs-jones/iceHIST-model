%
% schema = build_mcmc_parameter_schema(model_family,data_type,model_inputs)
%
% Builds the parameter schema used by the random-walk MCMC samplers.
%
% Supported random-walk MCMC targets:
%   OneStage:      constant, linear_thinning
%   IceSurface:    linear_thinning, multistage_piecewise, cyclic_curve
%   TimeSeries:    threshold/start-time
%   DynamicPeriods: shared start time / period duration
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function schema = build_mcmc_parameter_schema(model_family,data_type,model_inputs)

  if nargin < 3
      error('build_mcmc_parameter_schema requires model_family, data_type and model_inputs.');
  end

  model_family = lower(char(model_family));
  data_type = normalise_data_type_local(data_type);

  switch model_family

      case 'onestage'
          schema = build_onestage_schema(data_type,model_inputs);

      case 'icesurface'
          schema = build_icesurface_schema(data_type,model_inputs);

      case 'timeseries'
          schema = build_timeseries_schema(data_type,model_inputs);

      case {'periods','dynamicperiods','dynamic_periods'}
          schema = build_periods_schema(data_type,model_inputs);

      otherwise
          error('MCMC parameter schema is not implemented for model_family = %s.',model_family);

  end

  schema = apply_user_proposal_widths(schema,model_inputs);

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%% Schema builders %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function schema = build_onestage_schema(data_type,model_inputs)

  validate_data_type(data_type,'OneStage');

  cover_mode = get_char_field(model_inputs,'cover_mode','constant');
  cover_mode = normalise_onestage_cover_mode_local(cover_mode);

  switch cover_mode

      case 'constant'
          schema = build_onestage_constant_schema(model_inputs);

      case 'linear_thinning'
          schema = build_onestage_linear_schema(model_inputs);

      otherwise
          error('Unsupported OneStage cover_mode "%s".',cover_mode);

  end

end


function schema = build_onestage_constant_schema(model_inputs)

  schema = empty_schema();

  schema = add_required_bounds_param(schema,model_inputs,'start_time_bnds', ...
      'start_time_ka','Start time','ka','rand_start_t', ...
      'OneStage constant-cover MCMC requires inputsMC.start_time_bnds.');

  if is_valid_bounds(model_inputs,'final_duration_bnds')
      schema = add_param(schema,'final_duration_ka','Final-state duration', ...
          get_bounds(model_inputs,'final_duration_bnds'),'kyr','uniform','rand_final_duration');
  elseif is_valid_bounds(model_inputs,'final_state_duration_bnds')
      schema = add_param(schema,'final_duration_ka','Final-state duration', ...
          get_bounds(model_inputs,'final_state_duration_bnds'),'kyr','uniform','rand_final_duration');
  else
      if is_valid_bounds(model_inputs,'exposure_duration_bnds')
          schema = add_param(schema,'exposure_duration_ka','Exposure duration', ...
              get_bounds(model_inputs,'exposure_duration_bnds'),'kyr','uniform','rand_exposure_duration');
      end
      if is_valid_bounds(model_inputs,'burial_duration_bnds')
          schema = add_param(schema,'burial_duration_ka','Burial duration', ...
              get_bounds(model_inputs,'burial_duration_bnds'),'kyr','uniform','rand_burial_duration');
      end
      if ~(any(strcmp({schema.name},'exposure_duration_ka')) && any(strcmp({schema.name},'burial_duration_ka')))
          error('OneStage constant-cover MCMC requires final_duration_bnds, or both exposure_duration_bnds and burial_duration_bnds.');
      end
  end

  if is_valid_bounds(model_inputs,'cover_depth_bnds')
      schema = add_param(schema,'cover_depth_m','Burial cover depth', ...
          get_bounds(model_inputs,'cover_depth_bnds'),'m','uniform','rand_cover_depth');
  elseif is_valid_bounds(model_inputs,'ice_cover_depth_bnds')
      schema = add_param(schema,'cover_depth_m','Burial cover depth', ...
          get_bounds(model_inputs,'ice_cover_depth_bnds'),'m','uniform','rand_cover_depth');
  end

  schema = add_common_optional_params(schema,model_inputs);

end


function schema = build_onestage_linear_schema(model_inputs)

  schema = empty_schema();

  schema = add_required_bounds_param(schema,model_inputs,'start_time_bnds', ...
      'start_time_ka','Start time','ka','rand_start_t', ...
      'OneStage linear-thinning MCMC requires inputsMC.start_time_bnds.');

  schema = add_required_bounds_param(schema,model_inputs,'thinning_rate_bnds', ...
      'thinning_rate_mka','Thinning rate','m/ka','rand_thinning_rate', ...
      'OneStage linear-thinning MCMC requires inputsMC.thinning_rate_bnds.');

  schema = add_required_bounds_param(schema,model_inputs,'thinning_end_bnds', ...
      'thinning_end_ka','Thinning end time','ka','rand_thinning_end', ...
      'OneStage linear-thinning MCMC requires inputsMC.thinning_end_bnds.');

  if is_valid_bounds(model_inputs,'initial_ice_surface_bnds')
      schema = add_param(schema,'initial_ice_surface_m','Initial ice surface', ...
          get_bounds(model_inputs,'initial_ice_surface_bnds'),'m','uniform','rand_initial_ice_surface_m');
  elseif ~isfield(model_inputs,'initial_ice_surface_m') || isempty(model_inputs.initial_ice_surface_m)
      error('OneStage linear-thinning MCMC requires fixed inputsMC.initial_ice_surface_m or inputsMC.initial_ice_surface_bnds.');
  end

  schema = add_common_optional_params(schema,model_inputs);

end


function schema = build_icesurface_schema(data_type,model_inputs)

  validate_data_type(data_type,'IceSurface');

  mode = get_char_field(model_inputs,'ice_history_mode','multistage_piecewise');
  mode = normalise_ice_history_mode_local(mode);

  switch mode

      case 'linear_thinning'
          schema = build_icesurface_linear_schema(model_inputs);

      case 'multistage_piecewise'
          schema = build_icesurface_piecewise_schema(model_inputs);

      case 'cyclic_curve'
          schema = build_icesurface_cyclic_schema(model_inputs);

      case 'imported'
          error(['Imported IceSurface histories are discrete ensemble members and are not sampled by random-walk MCMC. ', ...
              'Use Model_icesurface_imported_ensemble_weights.m instead.']);

      otherwise
          error('Unsupported IceSurface ice_history_mode "%s".',mode);

  end

end


function schema = build_icesurface_linear_schema(model_inputs)

  schema = empty_schema();

  schema = add_required_bounds_param(schema,model_inputs,'start_time_bnds', ...
      'start_time_ka','Start time','ka','rand_start_t', ...
      'IceSurface linear-thinning MCMC requires inputsMC.start_time_bnds.');

  schema = add_required_bounds_param(schema,model_inputs,'thinning_rate_bnds', ...
      'thinning_rate_mka','Thinning rate','m/ka','rand_thinning_rate', ...
      'IceSurface linear-thinning MCMC requires inputsMC.thinning_rate_bnds.');

  schema = add_required_bounds_param(schema,model_inputs,'thinning_end_bnds', ...
      'thinning_end_ka','Thinning end time','ka','rand_thinning_end', ...
      'IceSurface linear-thinning MCMC requires inputsMC.thinning_end_bnds.');

  if is_valid_bounds(model_inputs,'initial_ice_surface_bnds')
      schema = add_param(schema,'initial_ice_surface_m','Initial ice surface', ...
          get_bounds(model_inputs,'initial_ice_surface_bnds'),'m','uniform','rand_initial_ice_surface_m');
  elseif ~isfield(model_inputs,'initial_ice_surface_m') || isempty(model_inputs.initial_ice_surface_m)
      error('IceSurface linear-thinning MCMC requires fixed inputsMC.initial_ice_surface_m or inputsMC.initial_ice_surface_bnds.');
  end

  if is_valid_bounds(model_inputs,'present_ice_surface_bnds')
      schema = add_param(schema,'present_ice_surface_m','Present ice surface', ...
          get_bounds(model_inputs,'present_ice_surface_bnds'),'m','uniform','present_ice_surface_m');
  elseif is_valid_bounds(model_inputs,'final_ice_surface_bnds')
      schema = add_param(schema,'present_ice_surface_m','Present ice surface', ...
          get_bounds(model_inputs,'final_ice_surface_bnds'),'m','uniform','present_ice_surface_m');
  end

  schema = add_common_optional_params(schema,model_inputs);

end


function schema = build_icesurface_piecewise_schema(model_inputs)

  schema = empty_schema();

  schema = add_required_bounds_param(schema,model_inputs,'start_time_bnds', ...
      'start_time_ka','Start time','ka','rand_start_t', ...
      'IceSurface multistage-piecewise MCMC requires inputsMC.start_time_bnds.');

  if is_valid_bounds(model_inputs,'present_ice_surface_bnds')
      schema = add_param(schema,'present_ice_surface_m','Present ice surface', ...
          get_bounds(model_inputs,'present_ice_surface_bnds'),'m','uniform','present_ice_surface_m');
  elseif is_valid_bounds(model_inputs,'final_ice_surface_bnds')
      schema = add_param(schema,'present_ice_surface_m','Present ice surface', ...
          get_bounds(model_inputs,'final_ice_surface_bnds'),'m','uniform','present_ice_surface_m');
  end

  if ~isfield(model_inputs,'stages') || isempty(model_inputs.stages) || ~isstruct(model_inputs.stages)
      error('IceSurface multistage_piecewise MCMC requires inputsMC.stages.');
  end

  for ss = 1:numel(model_inputs.stages)

      this_stage = model_inputs.stages(ss);

      if ~isfield(this_stage,'type') || isempty(this_stage.type)
          error('Each IceSurface stage must include a type field.');
      end

      stage_type = lower(char(this_stage.type));
      stage_prefix = ['stage' num2str(ss)];

      if isfield(this_stage,'duration_bnds') && isnumeric(this_stage.duration_bnds) && numel(this_stage.duration_bnds) == 2
          duration_bnds = this_stage.duration_bnds;
      elseif isfield(this_stage,'duration_bnds_ka') && isnumeric(this_stage.duration_bnds_ka) && numel(this_stage.duration_bnds_ka) == 2
          duration_bnds = this_stage.duration_bnds_ka;
      elseif isfield(this_stage,'duration_ka') && isnumeric(this_stage.duration_ka) && isscalar(this_stage.duration_ka)
          duration_bnds = [];
      else
          error('Stage %d must include duration_bnds/duration_bnds_ka or fixed duration_ka.',ss);
      end

      if ~isempty(duration_bnds)
          schema = add_param(schema,[stage_prefix '_duration_ka'], ...
              ['Stage ' num2str(ss) ' duration'], ...
              [duration_bnds(1) duration_bnds(2)], ...
              'kyr','uniform',['stages(' num2str(ss) ').rand_duration_ka']);
      end

      needs_change = any(strcmp(stage_type,{'thinning','thin','lowering','thickening','thicken','raising','rethickening'}));

      if needs_change

          if isfield(this_stage,'rate_bnds') && isnumeric(this_stage.rate_bnds) && numel(this_stage.rate_bnds) == 2
              schema = add_param(schema,[stage_prefix '_rate_mka'], ...
                  ['Stage ' num2str(ss) ' rate'], ...
                  [this_stage.rate_bnds(1) this_stage.rate_bnds(2)], ...
                  'm/ka','uniform',['stages(' num2str(ss) ').rand_rate_mka']);

          elseif isfield(this_stage,'rate_bnds_mka') && isnumeric(this_stage.rate_bnds_mka) && numel(this_stage.rate_bnds_mka) == 2
              schema = add_param(schema,[stage_prefix '_rate_mka'], ...
                  ['Stage ' num2str(ss) ' rate'], ...
                  [this_stage.rate_bnds_mka(1) this_stage.rate_bnds_mka(2)], ...
                  'm/ka','uniform',['stages(' num2str(ss) ').rand_rate_mka']);

          elseif isfield(this_stage,'delta_bnds') && isnumeric(this_stage.delta_bnds) && numel(this_stage.delta_bnds) == 2
              schema = add_param(schema,[stage_prefix '_delta_m'], ...
                  ['Stage ' num2str(ss) ' ice-surface change'], ...
                  [this_stage.delta_bnds(1) this_stage.delta_bnds(2)], ...
                  'm','uniform',['stages(' num2str(ss) ').rand_delta_m']);

          elseif isfield(this_stage,'delta_bnds_m') && isnumeric(this_stage.delta_bnds_m) && numel(this_stage.delta_bnds_m) == 2
              schema = add_param(schema,[stage_prefix '_delta_m'], ...
                  ['Stage ' num2str(ss) ' ice-surface change'], ...
                  [this_stage.delta_bnds_m(1) this_stage.delta_bnds_m(2)], ...
                  'm','uniform',['stages(' num2str(ss) ').rand_delta_m']);

          elseif isfield(this_stage,'rate_mka') || isfield(this_stage,'delta_m')
              % Fixed rate/change. No MCMC parameter is added.
          else
              error('Stage %d is %s and requires rate_bnds/rate_mka or delta_bnds/delta_m.',ss,stage_type);
          end

      end

  end

  schema = add_common_optional_params(schema,model_inputs);

end


function schema = build_icesurface_cyclic_schema(model_inputs)

  schema = empty_schema();

  schema = add_required_bounds_param(schema,model_inputs,'start_time_bnds', ...
      'start_time_ka','Start time','ka','rand_start_t', ...
      'IceSurface cyclic-curve MCMC requires inputsMC.start_time_bnds.');

  if is_valid_bounds(model_inputs,'baseline_bnds')
      schema = add_param(schema,'baseline_m','Baseline ice surface', ...
          get_bounds(model_inputs,'baseline_bnds'),'m','uniform','rand_baseline_m');
  elseif ~isfield(model_inputs,'baseline_m') || isempty(model_inputs.baseline_m)
      % make_ice_surface_history defaults baseline_m to zero. Keep this
      % behaviour rather than forcing users to sample it.
      baseline_default_is_used = true;
  end

  if is_valid_bounds(model_inputs,'amplitude_bnds')
      schema = add_param(schema,'amplitude_m','Cycle amplitude', ...
          get_bounds(model_inputs,'amplitude_bnds'),'m','uniform','rand_amplitude_m');
  elseif ~isfield(model_inputs,'amplitude_m') || isempty(model_inputs.amplitude_m)
      error('IceSurface cyclic-curve MCMC requires fixed inputsMC.amplitude_m or inputsMC.amplitude_bnds.');
  end

  if is_valid_bounds(model_inputs,'period_bnds')
      schema = add_param(schema,'period_ka','Cycle period', ...
          get_bounds(model_inputs,'period_bnds'),'ka','uniform','rand_period_ka');
  elseif is_valid_bounds(model_inputs,'period_bnds_ka')
      schema = add_param(schema,'period_ka','Cycle period', ...
          get_bounds(model_inputs,'period_bnds_ka'),'ka','uniform','rand_period_ka');
  elseif ~isfield(model_inputs,'period_ka') && ~isfield(model_inputs,'period_yr')
      error('IceSurface cyclic-curve MCMC requires fixed period_ka/period_yr or period_bnds.');
  end

  if is_valid_bounds(model_inputs,'phase_bnds')
      schema = add_param(schema,'phase','Cycle phase', ...
          get_bounds(model_inputs,'phase_bnds'),'fraction','uniform','rand_phase');
  end

  schema = add_common_optional_params(schema,model_inputs);

end


function schema = build_timeseries_schema(data_type,model_inputs)

  validate_data_type(data_type,'TimeSeries');

  schema = empty_schema();

  schema = add_required_bounds_param(schema,model_inputs,'threshold_frac_bnds', ...
      'threshold_frac','Threshold fraction','fraction','rand_threshold_frac', ...
      'TimeSeries MCMC requires inputsMC.threshold_frac_bnds.');

  if any(model_inputs.threshold_frac_bnds < 0) || any(model_inputs.threshold_frac_bnds > 1)
      error('TimeSeries threshold_frac_bnds must lie between 0 and 1.');
  end

  schema = add_required_bounds_param(schema,model_inputs,'start_time_bnds', ...
      'start_time_ka','Start time','ka','rand_start_t', ...
      'TimeSeries MCMC requires inputsMC.start_time_bnds.');

  if is_valid_bounds(model_inputs,'frac_buried_bnds')
      schema = add_param(schema,'frac_buried','Buried fraction of nominal exposure', ...
          get_bounds(model_inputs,'frac_buried_bnds'),'fraction','uniform','rand_frac_buried');
  elseif is_valid_bounds(model_inputs,'burial_frac_bnds')
      schema = add_param(schema,'frac_buried','Buried fraction of nominal exposure', ...
          get_bounds(model_inputs,'burial_frac_bnds'),'fraction','uniform','rand_frac_buried');
  end

  schema = add_common_optional_params(schema,model_inputs);

end


function schema = build_periods_schema(data_type,model_inputs)

  validate_data_type(data_type,'DynamicPeriods');

  schema = empty_schema();

  schema = add_required_bounds_param(schema,model_inputs,'start_time_bnds', ...
      'start_time_ka','Start time','ka','rand_start_t', ...
      'DynamicPeriods MCMC requires inputsMC.start_time_bnds.');

  if is_valid_bounds(model_inputs,'expo_dur_bnds')
      dur_bnds = model_inputs.expo_dur_bnds;
  elseif is_valid_bounds(model_inputs,'exposure_duration_bnds')
      dur_bnds = model_inputs.exposure_duration_bnds;
  elseif is_valid_bounds(model_inputs,'period_duration_bnds')
      dur_bnds = model_inputs.period_duration_bnds;
  elseif is_valid_bounds(model_inputs,'period_duration_bnds_ka')
      dur_bnds = model_inputs.period_duration_bnds_ka;
  else
      error('DynamicPeriods MCMC requires inputsMC.expo_dur_bnds or inputsMC.exposure_duration_bnds.');
  end

  schema = add_param(schema,'period_duration_ka','Period duration', ...
      [dur_bnds(1) dur_bnds(2)],'kyr','uniform','rand_expo_duration');

  if is_valid_bounds(model_inputs,'startexpo_bnds')
      schema = add_param(schema,'initial_exposure_duration_ka','Initial exposure duration', ...
          get_bounds(model_inputs,'startexpo_bnds'),'kyr','uniform','rand_startexpo');
  elseif is_valid_bounds(model_inputs,'initial_exposure_duration_bnds')
      schema = add_param(schema,'initial_exposure_duration_ka','Initial exposure duration', ...
          get_bounds(model_inputs,'initial_exposure_duration_bnds'),'kyr','uniform','rand_startexpo');
  end

  if any(strcmp(data_type,{'transect','core_transect'}))
      if is_valid_bounds(model_inputs,'burialfrac_bnds')
          schema = add_param(schema,'burial_fraction','Position-scaled burial fraction', ...
              get_bounds(model_inputs,'burialfrac_bnds'),'fraction','uniform','rand_burialfrac');
      elseif is_valid_bounds(model_inputs,'burial_fraction_bnds')
          schema = add_param(schema,'burial_fraction','Position-scaled burial fraction', ...
              get_bounds(model_inputs,'burial_fraction_bnds'),'fraction','uniform','rand_burialfrac');
      end
  end

  schema = add_common_optional_params(schema,model_inputs);

end


function schema = add_common_optional_params(schema,model_inputs)

  if is_valid_bounds(model_inputs,'snow_depth_bnds')
      schema = add_param(schema,'snow_depth_m','Snow depth', ...
          get_bounds(model_inputs,'snow_depth_bnds'),'m','uniform','rand_snow_depth');
  end

  if is_valid_bounds(model_inputs,'subaerial_erosion_bnds')
      schema = add_param(schema,'subaerial_erosion_mmka','Subaerial erosion', ...
          get_bounds(model_inputs,'subaerial_erosion_bnds'),'mm/ka','uniform','rand_subaerial_ero');
  end

  if is_valid_bounds(model_inputs,'subglacial_erosion_bnds')
      schema = add_param(schema,'subglacial_erosion_mmka','Subglacial erosion', ...
          get_bounds(model_inputs,'subglacial_erosion_bnds'),'mm/ka','uniform','rand_subglacial_ero');
  end

  if is_valid_bounds(model_inputs,'inheritance10_bnds')
      schema = add_param(schema,'inheritance10','Inherited 10Be', ...
          get_bounds(model_inputs,'inheritance10_bnds'),'atoms g^{-1}','uniform','rand_inheritance10');
  end
  if is_valid_bounds(model_inputs,'inheritance14_bnds')
      schema = add_param(schema,'inheritance14','Inherited 14C', ...
          get_bounds(model_inputs,'inheritance14_bnds'),'atoms g^{-1}','uniform','rand_inheritance14');
  end
  if is_valid_bounds(model_inputs,'inheritance26_bnds')
      schema = add_param(schema,'inheritance26','Inherited 26Al', ...
          get_bounds(model_inputs,'inheritance26_bnds'),'atoms g^{-1}','uniform','rand_inheritance26');
  end

end


function schema = apply_user_proposal_widths(schema,model_inputs)

  if isfield(model_inputs,'mcmc') && isstruct(model_inputs.mcmc) && isfield(model_inputs.mcmc,'proposal_widths')
      pw = model_inputs.mcmc.proposal_widths;
      for ii = 1:numel(schema)
          if isfield(pw,schema(ii).name) && ~isempty(pw.(schema(ii).name))
              schema(ii).proposal_width = pw.(schema(ii).name);
          end
      end
  end

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%% Utilities %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function schema = empty_schema()

  schema = struct('name',{},'display_name',{},'bounds',{},'units',{}, ...
      'prior_type',{},'proposal_width',{},'model_field',{});

end


function schema = add_required_bounds_param(schema,model_inputs,bounds_field,name,display_name,units,model_field,error_message)

  if is_valid_bounds(model_inputs,bounds_field)
      schema = add_param(schema,name,display_name,get_bounds(model_inputs,bounds_field),units,'uniform',model_field);
  else
      error(error_message);
  end

end


function schema = add_param(schema,name,display_name,bounds,units,prior_type,model_field)

  if bounds(2) < bounds(1)
      error('Bounds for %s must be [min max].',name);
  end

  range = bounds(2)-bounds(1);
  if range == 0
      proposal_width = 0;
  else
      proposal_width = 0.05 .* range;
  end

  p.name = name;
  p.display_name = display_name;
  p.bounds = bounds;
  p.units = units;
  p.prior_type = prior_type;
  p.proposal_width = proposal_width;
  p.model_field = model_field;

  schema(end+1) = p;

end


function tf = is_valid_bounds(s,field_name)

  tf = false;

  if isfield(s,field_name) && ~isempty(s.(field_name)) && isnumeric(s.(field_name)) && numel(s.(field_name)) == 2
      if all(~isnan(s.(field_name)))
          tf = true;
      end
  end

end


function bounds = get_bounds(s,field_name)

  x = s.(field_name);
  bounds = [x(1) x(2)];

end


function value = get_char_field(s,field_name,default_value)

  value = default_value;
  if isfield(s,field_name) && ~isempty(s.(field_name))
      value = s.(field_name);
      if isstring(value)
          value = char(value);
      elseif iscell(value)
          value = value{1};
      end
      value = char(value);
  end

end


function data_type = normalise_data_type_local(data_type)

  data_type = lower(char(data_type));
  data_type = strrep(data_type,'+','_');
  data_type = strrep(data_type,'-','_');

  if any(strcmp(data_type,{'coretransect','combined','both'}))
      data_type = 'core_transect';
  end

end


function validate_data_type(data_type,family_name)

  if ~any(strcmp(data_type,{'core','transect','core_transect'}))
      error('%s MCMC supports data_type = core, transect or core_transect.',family_name);
  end

end


function mode = normalise_onestage_cover_mode_local(mode)

  mode = lower(strtrim(char(mode)));

  switch mode
      case {'constant','constant_cover','constant-cover'}
          mode = 'constant';
      case {'linear','linear_thinning','linear-thinning','linear thinning','thinning'}
          mode = 'linear_thinning';
      otherwise
          error('Unsupported OneStage cover_mode "%s".',mode);
  end

end


function mode = normalise_ice_history_mode_local(mode)

  mode = lower(strtrim(char(mode)));

  switch mode
      case {'linear','linear_thinning','linear-thinning','linear thinning','thinning'}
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
