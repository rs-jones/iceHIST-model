%
% out = icesurface_transect(data,model_inputs,model_interval,n_iterations)
% out = icesurface_transect(data,model_inputs,model_interval,n_iterations,plot_fig)
%
% Computes predicted cosmogenic nuclide concentrations for surface/transect
% samples using an explicit ice-surface history as the exposure/burial
% driver.
%
% This function is most applicable to vertical/elevation transects, where the
% sample position/elevation is in the same vertical datum as the ice-surface
% history:
%
%   cover depth = max(0, ice-surface elevation - sample elevation)
%
% Horizontal transects can use the same plotting/output structure, but a
% margin-position history does not define ice thickness by itself. The first
% working implementation therefore uses vertical transects only.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function out = icesurface_transect(data,model_inputs,model_interval,n_iterations,plot_fig)

  % Check inputs
  if nargin < 4 || nargin > 5
      error('icesurface_transect has wrong number of inputs!');
  end
  if nargin < 5
      plot_fig = [];
  end
  if isempty(model_interval)
      model_interval = 1000;
  end
  if model_interval ~= 1000 && model_interval ~= 100 && model_interval ~= 10
      error('model_interval must be 10, 100 or 1000 years!');
  end
  if ~iscell(data)
      error('data must be a cell array of transect samples.');
  end

  transect_type = get_fixed_string(model_inputs,'transect_type','vertical');
  transect_type = lower(strtrim(transect_type));

  if strcmp(transect_type,'horizontal')
      error(['Horizontal IceSurface transects require an explicit rule linking ', ...
          'margin position to cover thickness. Use transect_type = vertical for now.']);
  elseif ~strcmp(transect_type,'vertical')
      error('transect_type must be vertical or horizontal.');
  end

  if isfield(model_inputs,'fm_options') && ~isempty(model_inputs.fm_options)
      fm_options = model_inputs.fm_options;
  else
      fm_options = struct();
  end
  if ~isfield(fm_options,'time_dependent_scaling')
      fm_options.time_dependent_scaling = false;
  end
  fm_options.time_dependent_cover = true;
  if ~isfield(fm_options,'time_dependent_erosion')
      fm_options.time_dependent_erosion = false;
  end
  fm_options.use_full_intervals = true;
  model_inputs.fm_options = fm_options;

  n_data = numel(data);
  sample_elevation_m = get_sample_positions(data,model_inputs);

  % Initialise the live figure once, using model sample positions
  if islogical(plot_fig) && isscalar(plot_fig) && plot_fig
      plot_fig = initialise_live_transect_plot(data,transect_type,sample_elevation_m);
  end

  model_fields = fieldnames(model_inputs);
  n_params = sum(startsWith(model_fields,'rand_'));
  if n_data > n_params
      DOF = n_data - n_params;
  else
      DOF = [];
  end

  suppress_progress = isfield(model_inputs,'suppress_progress') && logical(model_inputs.suppress_progress);
  if ~suppress_progress
      disp(strcat("Performing ", num2str(n_iterations)," IceSurface transect simulations..."));
  end

  for n = 1:n_iterations

      [pred_sum,scenario_diag] = run_transect_scenario(data,model_inputs,n,model_interval,sample_elevation_m,plot_fig);

      % Display predictions for the completed MC scenario
      if ~isempty(plot_fig)
          plot_fig = update_live_transect_plot(plot_fig,pred_sum,n);
      end
      these_misfits = calculate_transect_misfits(data,pred_sum,model_inputs);

      % Raw mean misfits
      out.misfit_1014(n) = these_misfits.misfit_1014;
      out.misfit_1026(n) = these_misfits.misfit_1026;
      out.misfit_10(n) = these_misfits.misfit_10;
      out.misfit_14(n) = these_misfits.misfit_14;
      out.misfit_26(n) = these_misfits.misfit_26;
      out.misfit_1014ratio(n) = these_misfits.misfit_1014ratio;
      out.misfit_1026ratio(n) = these_misfits.misfit_1026ratio;

      if ~isempty(DOF)
          out.rChi2_1014(n) = out.misfit_1014(n) ./ DOF;
          out.rChi2_1026(n) = out.misfit_1026(n) ./ DOF;
          out.rChi2_10(n) = out.misfit_10(n) ./ DOF;
          out.rChi2_14(n) = out.misfit_14(n) ./ DOF;
          out.rChi2_26(n) = out.misfit_26(n) ./ DOF;
          out.rChi2_1014ratio(n) = out.misfit_1014ratio(n) ./ DOF;
          out.rChi2_1026ratio(n) = out.misfit_1026ratio(n) ./ DOF;
      else
          out.rChi2_1014(n) = NaN;
          out.rChi2_1026(n) = NaN;
          out.rChi2_10(n) = NaN;
          out.rChi2_14(n) = NaN;
          out.rChi2_26(n) = NaN;
          out.rChi2_1014ratio(n) = NaN;
          out.rChi2_1026ratio(n) = NaN;
      end

      % Scenario-level consistency
      out.consistent_N10(n) = these_misfits.consistent_N10;
      out.consistent_N14(n) = these_misfits.consistent_N14;
      out.consistent_N26(n) = these_misfits.consistent_N26;
      out.consistent_1014(n) = these_misfits.consistent_1014;
      out.consistent_1026(n) = these_misfits.consistent_1026;

      % Sample-level consistency
      out.sample_consistent_N10(n,:) = these_misfits.sample_consistent_N10;
      out.sample_consistent_N14(n,:) = these_misfits.sample_consistent_N14;
      out.sample_consistent_N26(n,:) = these_misfits.sample_consistent_N26;

      % Predictions
      out.predN_10(n,:) = pred_sum.N10;
      out.predN_14(n,:) = pred_sum.N14;
      out.predN_26(n,:) = pred_sum.N26;

      % Diagnostics. Time exposed/buried is sample-specific in a vertical
      % transect, because each sample intersects the ice surface at a
      % different time.
      out.time_exposed(n,:) = scenario_diag.time_exposed;
      out.time_buried(n,:) = scenario_diag.time_buried;
      out.start_time_yr_rounded(n) = scenario_diag.start_time_yr_rounded;
      out.start_time_ka_rounded(n) = scenario_diag.start_time_yr_rounded ./ 1000;
      out.start_time_yr(n) = scenario_diag.start_time_yr;
      out.start_time_ka(n) = scenario_diag.start_time_yr ./ 1000;

      out.max_cover_depth_m(n,:) = scenario_diag.max_cover_depth_m;
      out.min_cover_depth_m(n,:) = scenario_diag.min_cover_depth_m;
      out.max_ice_surface_m(n) = scenario_diag.max_ice_surface_m;
      out.min_ice_surface_m(n) = scenario_diag.min_ice_surface_m;
      out.present_ice_surface_m(n) = scenario_diag.present_ice_surface_m;
      out.oldest_ice_surface_m(n) = scenario_diag.oldest_ice_surface_m;
      out.imported_index(n) = scenario_diag.imported_index;

      out.sample_position_m(n,:) = sample_elevation_m(:)';
      out.sample_height_m(n,:) = sample_elevation_m(:)';
      out.ice_history_mode{n} = scenario_diag.ice_history_mode;
      out.transect_type{n} = transect_type;

  end

  out = add_formal_fit_to_results(out,data,model_inputs);

out.data = data;
  out.model_interval = model_interval;
  out.n_iterations = n_iterations;
  out.DOF = DOF;
  out.fm_options = fm_options;
  out.model_inputs = model_inputs;
  out.sample_position_m_static = sample_elevation_m(:)';
  out.transect_type_global = transect_type;

  if ~suppress_progress
      disp('finished.');
  end

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%% Local functions %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [pred_sum,diag] = run_transect_scenario(data,model_inputs,n,model_interval,sample_elevation_m,plot_fig)

    n_data = numel(data);

    ice_history = make_ice_surface_history(model_inputs,n,model_interval, ...
        'sample_elevation_m',sample_elevation_m);

    if ~isfield(ice_history,'cover_depth_interval_cm') || ...
            isempty(ice_history.cover_depth_interval_cm) || ...
            ~isfield(ice_history,'exposed_or_not') || ...
            isempty(ice_history.exposed_or_not)

        ice_history = ensure_sample_cover_history_local(ice_history,sample_elevation_m,model_inputs);

    end

    cover_depth_interval_cm = ice_history.cover_depth_interval_cm;
    exposed_or_not_all = ice_history.exposed_or_not;

    pred_sum.N10 = NaN(1,n_data);
    pred_sum.N14 = NaN(1,n_data);
    pred_sum.N26 = NaN(1,n_data);

    time_exposed = NaN(1,n_data);
    time_buried = NaN(1,n_data);
    max_cover_depth_m = NaN(1,n_data);
    min_cover_depth_m = NaN(1,n_data);

    for s = 1:n_data

        if iscell(exposed_or_not_all)
            exposed_or_not = exposed_or_not_all{s};
        else
            exposed_or_not = exposed_or_not_all;
        end

        cover.z_cm = cover_depth_interval_cm(s,:);
        cover.density = ones(size(cover.z_cm)) .* get_optional_field(model_inputs,'density_ice',0.917);

        snow_depth_m = get_scenario_value(model_inputs,{'rand_snow_depth','snow_depth_m','snow_depth'},n,[]);
        if ~isempty(snow_depth_m)
            icefree = cover.z_cm <= 0;
            cover.z_cm(icefree) = snow_depth_m .* 100;
            cover.density(icefree) = get_optional_field(model_inputs,'density_snow',0.27);
        end

        fm_options = model_inputs.fm_options;
        fm_options.time_dependent_cover = true;
        fm_options.use_full_intervals = true;

        ee = get_erosion_struct(model_inputs,n);

        fm_options = add_inheritance_to_options(fm_options,model_inputs,n);

        predN = forward_model_ztCover_101426(exposed_or_not,{data{s}},cover,ee,fm_options);

        pred_sum.N10(s) = get_single_pred(predN,'N10');
        pred_sum.N14(s) = get_single_pred(predN,'N14');
        pred_sum.N26(s) = get_single_pred(predN,'N26');

        time_exposed(s) = exposed_or_not.time_exposed;
        time_buried(s) = exposed_or_not.time_buried;
        max_cover_depth_m(s) = max(cover.z_cm(:)) ./ 100;
        min_cover_depth_m(s) = min(cover.z_cm(:)) ./ 100;

    end

    diag = struct();
    diag.ice_history_mode = get_field_default(ice_history,'mode','icesurface');
    diag.time_exposed = time_exposed;
    diag.time_buried = time_buried;

    if isfield(ice_history,'start_time_yr_rounded')
        diag.start_time_yr_rounded = ice_history.start_time_yr_rounded;
    else
        diag.start_time_yr_rounded = ice_history.time(1);
    end

    if isfield(ice_history,'start_time_yr')
        diag.start_time_yr = ice_history.start_time_yr;
    else
        diag.start_time_yr = ice_history.time(1);
    end

    diag.max_cover_depth_m = max_cover_depth_m;
    diag.min_cover_depth_m = min_cover_depth_m;
    diag.max_ice_surface_m = max(ice_history.ice_surface_m(:));
    diag.min_ice_surface_m = min(ice_history.ice_surface_m(:));
    diag.present_ice_surface_m = ice_history.ice_surface_m(end);
    diag.oldest_ice_surface_m = ice_history.ice_surface_m(1);

    if isfield(ice_history,'imported_index')
        diag.imported_index = ice_history.imported_index;
    else
        diag.imported_index = NaN;
    end

    if ~isempty(plot_fig)
        drawnow;
    end

end


function pred = get_single_pred(predN,field_name)

    pred = NaN;

    if isfield(predN,'sum') && isfield(predN.sum,field_name) && ~isempty(predN.sum.(field_name))
        this_pred = predN.sum.(field_name);
        pred = this_pred(1);
    end

end


function mis = calculate_transect_misfits(data,pred_sum,model_inputs)

    n_data = numel(data);

    logical_N10 = ~isnan(pred_sum.N10);
    logical_N14 = ~isnan(pred_sum.N14);
    logical_N26 = ~isnan(pred_sum.N26);

    misfits_10 = NaN(1,n_data);
    misfits_14 = NaN(1,n_data);
    misfits_26 = NaN(1,n_data);
    misfits_1014ratio = NaN(1,n_data);
    misfits_1026ratio = NaN(1,n_data);

    sample_consistent_N10 = false(1,n_data);
    sample_consistent_N14 = false(1,n_data);
    sample_consistent_N26 = false(1,n_data);

    for i = 1:n_data

        if logical_N10(i)
            misfits_10(i) = ((pred_sum.N10(i) - data{i}.N10) ./ data{i}.dN10) .^ 2;
            sample_consistent_N10(i) = pred_sum.N10(i) >= data{i}.N10 - data{i}.dN10 && ...
                pred_sum.N10(i) <= data{i}.N10 + data{i}.dN10;
        end

        if logical_N14(i)
            misfits_14(i) = ((pred_sum.N14(i) - data{i}.N14) ./ data{i}.dN14) .^ 2;
            sample_consistent_N14(i) = pred_sum.N14(i) >= data{i}.N14 - data{i}.dN14 && ...
                pred_sum.N14(i) <= data{i}.N14 + data{i}.dN14;
        end

        if logical_N26(i)
            misfits_26(i) = ((pred_sum.N26(i) - data{i}.N26) ./ data{i}.dN26) .^ 2;
            sample_consistent_N26(i) = pred_sum.N26(i) >= data{i}.N26 - data{i}.dN26 && ...
                pred_sum.N26(i) <= data{i}.N26 + data{i}.dN26;
        end

        if logical_N10(i) && logical_N14(i)
            meas_ratio = data{i}.N14 ./ data{i}.N10;
            pred_ratio = pred_sum.N14(i) ./ pred_sum.N10(i);
            misfits_1014ratio(i) = (pred_ratio - meas_ratio) .^ 2;
        end

        if logical_N10(i) && logical_N26(i)
            meas_ratio = data{i}.N26 ./ data{i}.N10;
            pred_ratio = pred_sum.N26(i) ./ pred_sum.N10(i);
            misfits_1026ratio(i) = (pred_ratio - meas_ratio) .^ 2;
        end

    end

    rule = get_fixed_string(model_inputs,'consistency_rule','all');

    mis.sample_consistent_N10 = sample_consistent_N10;
    mis.sample_consistent_N14 = sample_consistent_N14;
    mis.sample_consistent_N26 = sample_consistent_N26;

    mis.consistent_N10 = apply_consistency_rule(sample_consistent_N10(logical_N10),rule);
    mis.consistent_N14 = apply_consistency_rule(sample_consistent_N14(logical_N14),rule);
    mis.consistent_N26 = apply_consistency_rule(sample_consistent_N26(logical_N26),rule);

    mis.consistent_1014 = mis.consistent_N10 && mis.consistent_N14;
    mis.consistent_1026 = mis.consistent_N10 && mis.consistent_N26;

    mis.misfit_10 = mean(misfits_10,'omitnan');
    mis.misfit_14 = mean(misfits_14,'omitnan');
    mis.misfit_26 = mean(misfits_26,'omitnan');
    mis.misfit_1014 = mean([misfits_10,misfits_14],'omitnan');
    mis.misfit_1026 = mean([misfits_10,misfits_26],'omitnan');
    mis.misfit_1014ratio = mean(misfits_1014ratio,'omitnan');
    mis.misfit_1026ratio = mean(misfits_1026ratio,'omitnan');

end


function tf = apply_consistency_rule(sample_flags,rule)

    if isempty(sample_flags)
        tf = false;
        return
    end

    rule = lower(char(rule));

    switch rule
        case 'all'
            tf = all(sample_flags);
        case 'any2'
            tf = any(sample_flags) && numel(find(sample_flags)) > 1;
        case 'any'
            tf = any(sample_flags);
        otherwise
            error('Unsupported consistency_rule. Use all, any2 or any.');
    end

end


function ice_history = ensure_sample_cover_history_local(ice_history,sample_elevation_m,model_inputs)

    if exist('ice_surface_to_sample_cover','file') ~= 2
        error(['IceSurface transect history is missing cover/exposure fields, ', ...
            'and ice_surface_to_sample_cover.m is not visible on the Matlab path.']);
    end

    cover_history = ice_surface_to_sample_cover( ...
        ice_history, ...
        sample_elevation_m, ...
        'cover_density',get_optional_field(model_inputs,'density_ice',0.917));

    copy_fields = {'sample_elevation_m','cover_depth_m','cover_depth_cm', ...
        'cover_depth_interval_m','cover_depth_interval_cm', ...
        'exposure_interval_logical','exposed_or_not', ...
        'time_exposed','time_buried'};

    for ff = 1:numel(copy_fields)
        this_field = copy_fields{ff};
        if isfield(cover_history,this_field)
            ice_history.(this_field) = cover_history.(this_field);
        end
    end

    if ~isfield(ice_history,'exposed_or_not') || isempty(ice_history.exposed_or_not)
        error('Could not construct per-sample exposed_or_not histories for IceSurface transect.');
    end
    if ~isfield(ice_history,'cover_depth_interval_cm') || isempty(ice_history.cover_depth_interval_cm)
        error('Could not construct per-sample cover_depth_interval_cm for IceSurface transect.');
    end

end


function ee = get_erosion_struct(model_inputs,n)

    rock_density = get_optional_field(model_inputs,'rock_density',2.7);

    subaerial = get_scenario_value(model_inputs,{'rand_subaerial_ero','subaerial_ero_rate','subaerial_erosion'},n,0);
    subglacial = get_scenario_value(model_inputs,{'rand_subglacial_ero','subglacial_ero_rate','subglacial_erosion'},n,0);

    ee.e_expo = subaerial .* 0.1 ./ 1000 .* rock_density;
    ee.e_bur = subglacial .* 0.1 ./ 1000 .* rock_density;

end


function sample_position_m = get_sample_positions(data,model_inputs)

    if isfield(model_inputs,'sample_positions_m') && ~isempty(model_inputs.sample_positions_m)
        sample_position_m = model_inputs.sample_positions_m(:);
        return
    end

    n_data = numel(data);
    sample_position_m = NaN(n_data,1);

    possible_fields = {'position','rel_position','elevation','elev','site_elevation_m','site_elevation'};

    for i = 1:n_data
        for f = 1:numel(possible_fields)
            this_field = possible_fields{f};
            if isfield(data{i},this_field) && ~isempty(data{i}.(this_field)) && isnumeric(data{i}.(this_field))
                this_value = data{i}.(this_field);
                sample_position_m(i) = this_value(1);
                break
            end
        end
    end

    if any(isnan(sample_position_m))
        error(['Could not determine sample positions for all transect samples. ', ...
            'Provide model_inputs.sample_positions_m, or ensure each data sample ', ...
            'contains a position/elevation field.']);
    end

end


function value = get_scenario_value(s,field_aliases,n,default_value)

    value = default_value;

    for ii = 1:numel(field_aliases)
        f = field_aliases{ii};

        if isfield(s,f) && ~isempty(s.(f))
            x = s.(f);

            if isscalar(x) || ischar(x) || isstring(x)
                value = x;
            else
                value = x(n);
            end

            return
        end
    end

end


function value = get_optional_field(s,field_name,default_value)

    value = default_value;
    if isfield(s,field_name) && ~isempty(s.(field_name))
        value = s.(field_name);
    end

end


function value = get_fixed_string(s,field_name,default_value)

    value = default_value;
    if isfield(s,field_name) && ~isempty(s.(field_name))
        value = s.(field_name);
    end
    if isstring(value)
        value = char(value);
    elseif iscell(value)
        value = value{1};
    end

end


function value = get_field_default(s,field_name,default_value)

    value = default_value;
    if isstruct(s) && isfield(s,field_name) && ~isempty(s.(field_name))
        value = s.(field_name);
    end

end
