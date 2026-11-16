%
% out = icesurface_core(data,model_inputs,model_interval,n_iterations)
% out = icesurface_core(data,model_inputs,model_interval,n_iterations,plot_fig)
%
% Computes predicted cosmogenic nuclide concentrations for a bedrock core
% using an explicit ice-surface history as the exposure/burial driver.
%
% This is the core/depth-profile engine for the IceSurface model family.
% It uses the shared ice-history component:
%
%   make_ice_surface_history.m
%   ice_surface_to_sample_cover.m
%
% to convert a sampled ice-surface history into cover depth and exposure/
% burial state, then calls the current generic forward model:
%
%   forward_model_ztCover_101426.m
%
% model_inputs should normally be prepared by run_icesurface.m. User-facing
% bounds are in ka, m/ka, or m; this engine receives sampled parameter
% arrays and extracts the values for each Monte Carlo iteration.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function out = icesurface_core(data,model_inputs,model_interval,n_iterations,plot_fig)

  % Check inputs
  if nargin < 4 || nargin > 5
      error('icesurface_core has wrong number of inputs!');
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
      error('data must be a cell array of core samples / model data rows.');
  end

  % Forward-model options. IceSurface histories use time-varying cover by
  % design, so full model-interval resolution is required.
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

  % Count sampled parameters for reduced chi-squared diagnostics. This is a
  % simple model-selection diagnostic rather than a strict statistical
  % statement.
  model_fields = fieldnames(model_inputs);
  n_params = sum(startsWith(model_fields,'rand_'));
  if n_data > n_params
      DOF = n_data - n_params;
  else
      DOF = [];
  end

  suppress_progress = isfield(model_inputs,'suppress_progress') && logical(model_inputs.suppress_progress);
  if ~suppress_progress
      disp(strcat("Performing ", num2str(n_iterations)," IceSurface core simulations..."));
  end

  for n = 1:n_iterations

      [pred_sum,scenario_diag] = run_core_scenario(data,model_inputs,n,model_interval,plot_fig);
      these_misfits = calculate_core_misfits(data,pred_sum);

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

      % Consistency flags
      out.consistent_N10(n) = these_misfits.consistent_N10;
      out.consistent_N14(n) = these_misfits.consistent_N14;
      out.consistent_N26(n) = these_misfits.consistent_N26;
      out.consistent_1014(n) = these_misfits.consistent_1014;
      out.consistent_1026(n) = these_misfits.consistent_1026;

      % Predictions
      out.predN_10(n,:) = pred_sum.N10;
      out.predN_14(n,:) = pred_sum.N14;
      out.predN_26(n,:) = pred_sum.N26;

      % Scenario diagnostics
      out.time_exposed(n) = scenario_diag.time_exposed;
      out.time_buried(n) = scenario_diag.time_buried;
      out.start_time_yr_rounded(n) = scenario_diag.start_time_yr_rounded;
      out.start_time_ka_rounded(n) = scenario_diag.start_time_yr_rounded ./ 1000;
      out.start_time_yr(n) = scenario_diag.start_time_yr;
      out.start_time_ka(n) = scenario_diag.start_time_yr ./ 1000;

      out.max_cover_depth_m(n) = scenario_diag.max_cover_depth_m;
      out.min_cover_depth_m(n) = scenario_diag.min_cover_depth_m;
      out.max_ice_surface_m(n) = scenario_diag.max_ice_surface_m;
      out.min_ice_surface_m(n) = scenario_diag.min_ice_surface_m;
      out.present_ice_surface_m(n) = scenario_diag.present_ice_surface_m;
      out.oldest_ice_surface_m(n) = scenario_diag.oldest_ice_surface_m;
      out.imported_index(n) = scenario_diag.imported_index;

      out.ice_history_mode{n} = scenario_diag.ice_history_mode;

  end

  out = add_formal_fit_to_results(out,data,model_inputs);

out.data = data;
  out.model_interval = model_interval;
  out.n_iterations = n_iterations;
  out.DOF = DOF;
  out.fm_options = fm_options;
  out.model_inputs = model_inputs;

  if ~suppress_progress
      disp('finished.');
  end

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%% Local functions %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [pred_sum,diag] = run_core_scenario(data,model_inputs,n,model_interval,plot_fig)

    % The core is represented by a single site elevation. This must use the
    % same vertical datum as the generated/imported ice-surface history.
    site_elevation_m = get_site_elevation(model_inputs,data);

    ice_history = make_ice_surface_history(model_inputs,n,model_interval, ...
        'sample_elevation_m',site_elevation_m);

    exposed_or_not = ice_history.exposed_or_not;

    cover.z_cm = ice_history.cover_depth_interval_cm;
    cover.density = ones(size(cover.z_cm)) .* get_optional_field(model_inputs,'density_ice',0.917);

    % Optional snow cover during exposed / ice-free intervals
    snow_depth_m = get_scenario_value(model_inputs,{'rand_snow_depth','snow_depth_m','snow_depth'},n,[]);
    if ~isempty(snow_depth_m)
        icefree = cover.z_cm <= 0;
        cover.z_cm(icefree) = snow_depth_m .* 100;
        cover.density(icefree) = get_optional_field(model_inputs,'density_snow',0.27);
    end

    fm_options = add_inheritance_to_options(model_inputs.fm_options,model_inputs,n);
    fm_options.time_dependent_cover = true;
    fm_options.use_full_intervals = true;

    ee = get_erosion_struct(model_inputs,n);

    predN = forward_model_ztCover_101426(exposed_or_not,data,cover,ee,fm_options);

    n_data = numel(data);

    pred_sum.N10 = get_pred_field(predN,'N10',n_data);
    pred_sum.N14 = get_pred_field(predN,'N14',n_data);
    pred_sum.N26 = get_pred_field(predN,'N26',n_data);

    diag = build_diag(ice_history,cover);

    if ~isempty(plot_fig)

        % Use the nuclides actually predicted for this iteration
        logical_N10 = ~isnan(pred_sum.N10);
        logical_N14 = ~isnan(pred_sum.N14);
        logical_N26 = ~isnan(pred_sum.N26);
        logical_101426 = [logical_N10; logical_N14; logical_N26];

        nuclides = [];
        if any(logical_N10), nuclides(end+1) = 10; end
        if any(logical_N14), nuclides(end+1) = 14; end
        if any(logical_N26), nuclides(end+1) = 26; end

        plot_history = exposed_or_not;
        plot_history.reduced_values = double(plot_history.reduced_logical);

        % Display the exposure/burial history that produced these predictions
        ts_plot = plot_expbur_time(plot_history,plot_fig);

        % Update predicted concentrations without clearing measured data
        hold(plot_fig(2),'on');
        if ~isempty(nuclides)
            plot_core_concs_pred(data,plot_fig,predN.sum,nuclides,logical_101426,[]);
        end

        % Show the exposure/burial intervals beneath the time-series
        plot_ExpBur(plot_history,ts_plot,plot_fig);

        drawnow;
    end

end


function pred = get_pred_field(predN,field_name,n_data)

    if isfield(predN,'sum') && isfield(predN.sum,field_name)
        pred = predN.sum.(field_name);
    else
        pred = NaN(1,n_data);
    end

end


function diag = build_diag(ice_history,cover)

    diag = struct();

    diag.ice_history_mode = get_field_default(ice_history,'mode','icesurface');

    if isfield(ice_history,'exposed_or_not') && isstruct(ice_history.exposed_or_not)
        diag.time_exposed = ice_history.exposed_or_not.time_exposed;
        diag.time_buried = ice_history.exposed_or_not.time_buried;
    else
        diag.time_exposed = NaN;
        diag.time_buried = NaN;
    end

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

    diag.max_cover_depth_m = max(cover.z_cm(:)) ./ 100;
    diag.min_cover_depth_m = min(cover.z_cm(:)) ./ 100;

    diag.max_ice_surface_m = max(ice_history.ice_surface_m(:));
    diag.min_ice_surface_m = min(ice_history.ice_surface_m(:));
    diag.present_ice_surface_m = ice_history.ice_surface_m(end);
    diag.oldest_ice_surface_m = ice_history.ice_surface_m(1);

    if isfield(ice_history,'imported_index')
        diag.imported_index = ice_history.imported_index;
    else
        diag.imported_index = NaN;
    end

end


function mis = calculate_core_misfits(data,pred_sum)

    n_data = numel(data);

    logical_N10 = ~isnan(pred_sum.N10);
    logical_N14 = ~isnan(pred_sum.N14);
    logical_N26 = ~isnan(pred_sum.N26);

    misfits_10 = NaN(1,n_data);
    misfits_14 = NaN(1,n_data);
    misfits_26 = NaN(1,n_data);
    misfits_1014ratio = NaN(1,n_data);
    misfits_1026ratio = NaN(1,n_data);

    consistent_10_sample = false(1,n_data);
    consistent_14_sample = false(1,n_data);
    consistent_26_sample = false(1,n_data);

    for i = 1:n_data

        if logical_N10(i)
            misfits_10(i) = ((pred_sum.N10(i) - data{i}.N10) ./ data{i}.dN10) .^ 2;
            consistent_10_sample(i) = pred_sum.N10(i) >= data{i}.N10 - data{i}.dN10 && ...
                pred_sum.N10(i) <= data{i}.N10 + data{i}.dN10;
        end

        if logical_N14(i)
            misfits_14(i) = ((pred_sum.N14(i) - data{i}.N14) ./ data{i}.dN14) .^ 2;
            consistent_14_sample(i) = pred_sum.N14(i) >= data{i}.N14 - data{i}.dN14 && ...
                pred_sum.N14(i) <= data{i}.N14 + data{i}.dN14;
        end

        if logical_N26(i)
            misfits_26(i) = ((pred_sum.N26(i) - data{i}.N26) ./ data{i}.dN26) .^ 2;
            consistent_26_sample(i) = pred_sum.N26(i) >= data{i}.N26 - data{i}.dN26 && ...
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

    mis.misfit_10 = mean(misfits_10,'omitnan');
    mis.misfit_14 = mean(misfits_14,'omitnan');
    mis.misfit_26 = mean(misfits_26,'omitnan');
    mis.misfit_1014 = mean([misfits_10,misfits_14],'omitnan');
    mis.misfit_1026 = mean([misfits_10,misfits_26],'omitnan');
    mis.misfit_1014ratio = mean(misfits_1014ratio,'omitnan');
    mis.misfit_1026ratio = mean(misfits_1026ratio,'omitnan');

    % Consistency requires every measured sample of a nuclide to be within
    % its 1-sigma interval (including when only one sample is available).
    measured_10 = cellfun(@(s) isfield(s,'nuclide10') && logical(s.nuclide10),data);
    measured_14 = cellfun(@(s) isfield(s,'nuclide14') && logical(s.nuclide14),data);
    measured_26 = cellfun(@(s) isfield(s,'nuclide26') && logical(s.nuclide26),data);
    mis.consistent_N10 = any(measured_10) && all(consistent_10_sample(measured_10));
    mis.consistent_N14 = any(measured_14) && all(consistent_14_sample(measured_14));
    mis.consistent_N26 = any(measured_26) && all(consistent_26_sample(measured_26));

    mis.consistent_1014 = mis.consistent_N10 && mis.consistent_N14;
    mis.consistent_1026 = mis.consistent_N10 && mis.consistent_N26;

end


function ee = get_erosion_struct(model_inputs,n)

    rock_density = get_optional_field(model_inputs,'rock_density',2.7);

    subaerial = get_scenario_value(model_inputs,{'rand_subaerial_ero','subaerial_ero_rate','subaerial_erosion'},n,0);
    subglacial = get_scenario_value(model_inputs,{'rand_subglacial_ero','subglacial_ero_rate','subglacial_erosion'},n,0);

    % User-facing erosion rates are mm/ka. Convert to g cm^-2 yr^-1
    ee.e_expo = subaerial .* 0.1 ./ 1000 .* rock_density;
    ee.e_bur = subglacial .* 0.1 ./ 1000 .* rock_density;

end


function site_elevation_m = get_site_elevation(model_inputs,data)

    % Use an explicit user-provided site elevation if supplied. Otherwise,
    % infer it from the input sample data. The datum must match the
    % ice-surface history datum.
    if isfield(model_inputs,'site_elevation_m') && ~isempty(model_inputs.site_elevation_m) && isnumeric(model_inputs.site_elevation_m)
        if all(isfinite(model_inputs.site_elevation_m(:)))
            site_elevation_m = model_inputs.site_elevation_m(1);
            return
        end
    end

    if isfield(model_inputs,'site_elevation') && ~isempty(model_inputs.site_elevation) && isnumeric(model_inputs.site_elevation)
        if all(isfinite(model_inputs.site_elevation(:)))
            site_elevation_m = model_inputs.site_elevation(1);
            return
        end
    end

    possible_fields = {'elevation','elev','site_elevation_m','site_elevation','position','rel_position'};

    for i = 1:numel(data)
        for ii = 1:numel(possible_fields)
            f = possible_fields{ii};
            if isfield(data{i},f) && ~isempty(data{i}.(f)) && isnumeric(data{i}.(f))
                this_elev = data{i}.(f);
                if all(isfinite(this_elev(:)))
                    site_elevation_m = this_elev(1);
                    return
                end
            end
        end
    end

    error(['Could not determine core-site elevation. Provide ', ...
        'inputsMC.site_elevation_m, or include elevation/position data in ', ...
        'the input file.']);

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


function value = get_field_default(s,field_name,default_value)

    value = default_value;
    if isstruct(s) && isfield(s,field_name) && ~isempty(s.(field_name))
        value = s.(field_name);
    end

end
