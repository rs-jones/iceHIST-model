%
% out = periods_transect(data,model_inputs,model_interval,n_iterations)
% out = periods_transect(data,model_inputs,model_interval,n_iterations,plot_fig)
%
% Computes predicted cosmogenic nuclide concentrations for surface /
% transect samples using the dynamic-periods exposure/burial model.
%
% This is the surface/transect equivalent of periods_core.m. It uses the
% same scenario generator as the core dynamic-periods model:
%
%   var_periods_logical.m
%
% and the same generic forward model:
%
%   forward_model_ztCover_101426.m
%
% This transect implementation applies the same dynamic periods of exposure
% and burial to each transect sample, with a fixed burial cover depth and 
% optional snow cover during exposed intervals. Sample positions are 
% retained for plotting and for optional burial-fraction scaling. 
% For explicit ice-surface thinning histories, use the one-stage
% linear-thinning model.
%
% Required / recommended model_inputs fields are normally prepared by
% run_periods.m:
%
%   rand_start_t             model start time, ka BP
%   rand_expo_duration       duration of each prescribed exposure/burial
%                            window, kyr
%   expo_mids                mid-points of exposure/burial windows, ka BP
%   recent_exp               optional final exposure duration, kyr
%   density_ice              ice density, g cm^-3
%   density_snow             snow density, g cm^-3
%   rock_density             rock density, g cm^-3
%   fm_options               forward-model options
%
% Optional:
%
%   rand_startexpo           initial exposure duration at model start, kyr
%   rand_snow_depth          snow depth during exposed intervals, m
%   rand_subaerial_ero       subaerial erosion rate, mm ka^-1
%   rand_subglacial_ero      subglacial erosion rate, mm ka^-1
%   sample_height_m          sample height above ground, m; useful for
%                            erratics because snow shielding is reduced by
%                            this height
%   consistency_rule         'all', 'any2' or 'any'. Default is 'all' for
%                            transects.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function out = periods_transect(data,model_inputs,model_interval,n_iterations,plot_fig)

  % Check inputs
  if (nargin < 4 || nargin > 5)
      error('periods_transect has wrong number of inputs!');
  end
  if (nargin < 5)
      plot_fig = [];
  end

  if isempty(model_interval)
      model_interval = 1000;
  end
  if (model_interval ~= 1000 && model_interval ~= 100 && model_interval ~= 10)
      error('model_interval must be 10, 100 or 1000 years!');
  end

  if ~iscell(data)
      error('data must be a cell array of surface/transect sample structures.');
  end


  % Number of floating parameters. This is used only for a simple reduced
  % chi-squared diagnostic. The raw mean misfits are always retained.
  model_fields = fieldnames(model_inputs);
  n_params = sum(contains(model_fields,'rand'));

  if numel(data) > n_params
      DOF = numel(data) - n_params;
  else
      DOF = [];
  end


  % Forward-model options. Reduced exposure/burial intervals are safe for
  % fixed cover and constant erosion rates. Full model-interval resolution is
  % used when requested by time-dependent scaling or other time-varying terms.
  if isfield(model_inputs,'fm_options') && ~isempty(model_inputs.fm_options)
      fm_options = model_inputs.fm_options;
  else
      fm_options = struct();
  end
  if ~isfield(fm_options,'time_dependent_scaling'), fm_options.time_dependent_scaling = false; end
  if ~isfield(fm_options,'time_dependent_cover'),   fm_options.time_dependent_cover = false;   end
  if ~isfield(fm_options,'time_dependent_erosion'), fm_options.time_dependent_erosion = false; end
  if ~isfield(fm_options,'use_full_intervals')
      fm_options.use_full_intervals = fm_options.time_dependent_scaling || ...
          fm_options.time_dependent_cover || fm_options.time_dependent_erosion;
  end
  model_inputs.fm_options = fm_options;


  % Get sample positions along the transect. For a vertical transect, these
  % are generally elevations or relative heights. For a horizontal
  % transect, they may be distances from a modern terminus. In this dynamic-
  % periods implementation, positions are mainly retained for plotting and
  % optional burial-fraction scaling.
  sample_positions_m = get_sample_positions(data,model_inputs);

  % Initialise the live figure once, using model sample positions.
  if islogical(plot_fig) && isscalar(plot_fig) && plot_fig
      transect_type = get_fixed_string(model_inputs,'transect_type','vertical');
      plot_fig = initialise_live_transect_plot(data,transect_type,sample_positions_m);
  end
  sample_height_m = get_sample_heights(data,model_inputs);

  consistency_rule = get_fixed_string(model_inputs,'consistency_rule','all');
  consistency_rule = lower(strtrim(consistency_rule));


  % Calculate for each scenario
  if ~isfield(model_inputs,'suppress_progress') || ~logical(model_inputs.suppress_progress)
      disp(strcat("Performing ", num2str(n_iterations)," transect simulations..."));
  end

  n_samples = numel(data);

  for n = 1:n_iterations

      sample_misfits_10 = NaN(1,n_samples);
      sample_misfits_14 = NaN(1,n_samples);
      sample_misfits_26 = NaN(1,n_samples);
      sample_misfits_1014ratio = NaN(1,n_samples);
      sample_misfits_1026ratio = NaN(1,n_samples);

      sample_consistent_N10 = false(1,n_samples);
      sample_consistent_N14 = false(1,n_samples);
      sample_consistent_N26 = false(1,n_samples);

      sample_has_N10 = false(1,n_samples);
      sample_has_N14 = false(1,n_samples);
      sample_has_N26 = false(1,n_samples);

      for s = 1:n_samples

          % Build one-sample cell array because the generic forward model
          % expects data to be supplied as a cell array of sample structures.
          this_sample = data(s);

          % Build this sample's exposure/burial history and cover depth
          these_inputs = get_sample_iteration_inputs( ...
              model_inputs,n,s,sample_positions_m(s),sample_height_m(s),model_interval);

          % Calculate predicted concentrations and sample-level misfit
          this_fit = fit_sample(this_sample,these_inputs,model_interval,plot_fig);

          % Save predictions for this sample and scenario
          out.predN_10(n,s) = this_fit.predN_10;
          out.predN_14(n,s) = this_fit.predN_14;
          out.predN_26(n,s) = this_fit.predN_26;

          sample_misfits_10(s) = this_fit.misfit_10;
          sample_misfits_14(s) = this_fit.misfit_14;
          sample_misfits_26(s) = this_fit.misfit_26;
          sample_misfits_1014ratio(s) = this_fit.misfit_1014ratio;
          sample_misfits_1026ratio(s) = this_fit.misfit_1026ratio;

          sample_consistent_N10(s) = this_fit.consistent_N10;
          sample_consistent_N14(s) = this_fit.consistent_N14;
          sample_consistent_N26(s) = this_fit.consistent_N26;

          sample_has_N10(s) = this_fit.has_N10;
          sample_has_N14(s) = this_fit.has_N14;
          sample_has_N26(s) = this_fit.has_N26;

          % Exposure and cover diagnostics are stored by sample so that this
          % output structure is compatible with transect plots and with
          % position-dependent period histories.
          out.time_exposed(n,s) = this_fit.time_exposed;
          out.time_buried(n,s) = this_fit.time_buried;

          out.start_time_yr(n,s) = this_fit.start_time_yr;
          out.start_time_ka(n,s) = this_fit.start_time_yr ./ 1000;
          out.start_time_yr_rounded(n,s) = this_fit.start_time_yr_rounded;
          out.start_time_ka_rounded(n,s) = this_fit.start_time_yr_rounded ./ 1000;

          out.expo_duration_ka(n,s) = this_fit.expo_duration_ka;
          out.expo_duration_ka_rounded(n,s) = this_fit.expo_duration_ka_rounded;

          out.max_cover_depth_m(n,s) = this_fit.max_cover_depth_m;
          out.min_cover_depth_m(n,s) = this_fit.min_cover_depth_m;

          out.sample_position_m(n,s) = sample_positions_m(s);
          out.sample_height_m(n,s) = sample_height_m(s);
          out.frac_buried(n,s) = this_fit.frac_buried;

      end


      % Display predictions after all samples in this MC scenario
      if ~isempty(plot_fig)
          pred_sum = struct('N10',out.predN_10(n,:), ...
                            'N14',out.predN_14(n,:), ...
                            'N26',out.predN_26(n,:));
          plot_fig = update_live_transect_plot(plot_fig,pred_sum,n);
      end

      % Scenario-level mean misfits
      out.misfit_10(n) = mean(sample_misfits_10,'omitnan');
      out.misfit_14(n) = mean(sample_misfits_14,'omitnan');
      out.misfit_26(n) = mean(sample_misfits_26,'omitnan');

      if any(sample_has_N10) && any(sample_has_N14)
          out.misfit_1014(n) = mean([sample_misfits_10,sample_misfits_14],'omitnan');
          out.misfit_1014ratio(n) = mean(sample_misfits_1014ratio,'omitnan');
      else
          out.misfit_1014(n) = NaN;
          out.misfit_1014ratio(n) = NaN;
      end

      if any(sample_has_N10) && any(sample_has_N26)
          out.misfit_1026(n) = mean([sample_misfits_10,sample_misfits_26],'omitnan');
          out.misfit_1026ratio(n) = mean(sample_misfits_1026ratio,'omitnan');
      else
          out.misfit_1026(n) = NaN;
          out.misfit_1026ratio(n) = NaN;
      end

      % Reduced chi-squared diagnostics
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

      % Sample-level consistency matrices are retained so users can inspect
      % which sample(s) control the transect fit.
      out.sample_consistent_N10(n,:) = sample_consistent_N10;
      out.sample_consistent_N14(n,:) = sample_consistent_N14;
      out.sample_consistent_N26(n,:) = sample_consistent_N26;

      out.sample_has_N10(n,:) = sample_has_N10;
      out.sample_has_N14(n,:) = sample_has_N14;
      out.sample_has_N26(n,:) = sample_has_N26;

      % Scenario-level consistency. For transects, the default rule is
      % stricter than the core/depth-profile default: all measured samples
      % for a nuclide must be within 1 sigma. This is appropriate when the
      % transect is being used as a spatial exposure/burial constraint.
      out.consistent_N10(n) = apply_consistency_rule(sample_consistent_N10,sample_has_N10,consistency_rule);
      out.consistent_N14(n) = apply_consistency_rule(sample_consistent_N14,sample_has_N14,consistency_rule);
      out.consistent_N26(n) = apply_consistency_rule(sample_consistent_N26,sample_has_N26,consistency_rule);

      out.consistent_1014(n) = out.consistent_N10(n) && out.consistent_N14(n);
      out.consistent_1026(n) = out.consistent_N10(n) && out.consistent_N26(n);

  end

  out = add_formal_fit_to_results(out,data,model_inputs);

out.data = data;
  out.model_type = 'periods';
  out.data_type = 'transect';
  out.transect_type_global = get_fixed_string(model_inputs,'transect_type','vertical');
  out.consistency_rule = consistency_rule;

  if ~isfield(model_inputs,'suppress_progress') || ~logical(model_inputs.suppress_progress)
      disp('finished.');
  end

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%% Local functions %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function these_inputs = get_sample_iteration_inputs(model_inputs,n,s,sample_position_m,sample_height_m,model_interval)

    these_inputs = struct();

    these_inputs.fm_options = add_inheritance_to_options(model_inputs.fm_options,model_inputs,n);
    these_inputs.density_ice = get_optional_field(model_inputs,'density_ice',0.917);
    these_inputs.density_snow = get_optional_field(model_inputs,'density_snow',0.27);
    these_inputs.rock_density = get_optional_field(model_inputs,'rock_density',2.7);

    % Optional erosion rates remain in user-facing mm/ka here. fit_sample
    % converts them to g cm^-2 yr^-1 before calling the forward model.
    these_inputs.subaerial_ero_rate = get_random_or_empty(model_inputs,'rand_subaerial_ero',n);
    these_inputs.subglacial_ero_rate = get_random_or_empty(model_inputs,'rand_subglacial_ero',n);

    % Optional snow depth during exposed intervals. For erratics or boulders,
    % the effective snow shielding may be less than the snow depth above the
    % ground because the sample surface is elevated.
    snow_depth_m = get_random_or_empty(model_inputs,'rand_snow_depth',n);
    if ~isempty(snow_depth_m)
        snow_depth_m = max(0,snow_depth_m - sample_height_m);
    end
    these_inputs.snow_depth_m = snow_depth_m;

    % Optional burial fraction. Samples at different positions could be
    % buried for a fraction of periods otherwise treated as exposed. If
    % sample-specific fractions are supplied by run_periods, use them.
    frac_buried = 0;
    if isfield(model_inputs,'sample_burial_fracs') && ~isempty(model_inputs.sample_burial_fracs)
        frac_buried = model_inputs.sample_burial_fracs(n,s);
    elseif isfield(model_inputs,'rand_burialfrac') && ~isempty(model_inputs.rand_burialfrac)
        frac_buried = model_inputs.rand_burialfrac(n);
    end
    frac_buried = max(0,min(1,frac_buried));

    % Generate exposure and burial periods for this scenario/sample
    this_model_time = model_inputs.rand_start_t(n);       % ka BP
    this_expo_dur = model_inputs.rand_expo_duration(n);   % ka

    if isfield(model_inputs,'rand_startexpo') && ~isempty(model_inputs.rand_startexpo)
        this_start_exp = model_inputs.rand_startexpo(n);  % ka
    else
        this_start_exp = [];
    end

    if isfield(model_inputs,'recent_exp')
        recent_exp = model_inputs.recent_exp;
    else
        recent_exp = [];
    end

    mids_type = get_fixed_string(model_inputs,'mids_type','exposure');

    these_inputs.exposed_or_not = var_periods_logical( ...
        this_model_time,model_inputs.expo_mids,this_expo_dur, ...
        mids_type,this_start_exp,recent_exp,model_interval,frac_buried);

    % Choose reduced or full-resolution intervals to match the forward model
    if these_inputs.fm_options.use_full_intervals
        cover_logical = these_inputs.exposed_or_not.logical(1:end-1);
    else
        cover_logical = these_inputs.exposed_or_not.reduced_logical;
    end

    % Constant ice cover during buried intervals. Default is 250 m ice.
    ice_cover_depth_m = get_optional_field(model_inputs,'ice_cover_depth_m',250);
    cover_depth_m = (~logical(cover_logical)) .* ice_cover_depth_m;

    cover_depth_cm = cover_depth_m .* 100;
    cover_density = ones(size(cover_depth_cm)) .* these_inputs.density_ice;

    % Add constant snow cover during exposed intervals, if applicable
    if ~isempty(these_inputs.snow_depth_m)
        icefree_logical = logical(cover_logical);
        cover_depth_cm(icefree_logical) = these_inputs.snow_depth_m .* 100;
        cover_density(icefree_logical) = these_inputs.density_snow;
    end

    these_inputs.cover.z_cm = cover_depth_cm;
    these_inputs.cover.density = cover_density;

    these_inputs.start_time_yr = this_model_time .* 1000;
    these_inputs.start_time_yr_rounded = these_inputs.exposed_or_not.time(1);
    these_inputs.expo_duration_ka = this_expo_dur;
    these_inputs.expo_duration_ka_rounded = round(this_expo_dur .* 1000 ./ model_interval) .* model_interval ./ 1000;

    [these_inputs.time_exposed,these_inputs.time_buried] = get_expbur_times(these_inputs.exposed_or_not);

    these_inputs.max_cover_depth_m = max(cover_depth_cm)./100;
    these_inputs.min_cover_depth_m = min(cover_depth_cm)./100;
    these_inputs.sample_position_m = sample_position_m;
    these_inputs.sample_height_m = sample_height_m;
    these_inputs.frac_buried = frac_buried;

end


function out = fit_sample(data,inputs,model_interval,plot_fig)

    % Set cover and forward-model options
    cover = inputs.cover;
    fm_options = inputs.fm_options;

    % Convert erosion rates from mm/ka to g cm^-2 yr^-1
    ee.e_expo = 0; % Erosion rate during exposure
    ee.e_bur = 0;  % Erosion rate during burial

    if isfield(inputs,'subaerial_ero_rate') && ~isempty(inputs.subaerial_ero_rate)
        ee.e_expo = inputs.subaerial_ero_rate .* 0.1 ./ 1000 .* inputs.rock_density;
    end

    if isfield(inputs,'subglacial_ero_rate') && ~isempty(inputs.subglacial_ero_rate)
        ee.e_bur = inputs.subglacial_ero_rate .* 0.1 ./ 1000 .* inputs.rock_density;
    end

    % Calculate predicted concentrations. "data" is a one-sample cell array.
    % Inheritance / initial-inventory options have already been added to
    % inputs.fm_options for this scenario by get_sample_iteration_inputs.
    predN = forward_model_ztCover_101426(inputs.exposed_or_not,data,cover,ee,fm_options);

    % Determine which nuclides were predicted for this sample
    has_N10 = isfield(predN.sum,'N10') && ~isnan(predN.sum.N10(1));
    has_N14 = isfield(predN.sum,'N14') && ~isnan(predN.sum.N14(1));
    has_N26 = isfield(predN.sum,'N26') && ~isnan(predN.sum.N26(1));

    if has_N10
        predN_10 = predN.sum.N10(1);
    else
        predN_10 = NaN;
    end

    if has_N14
        predN_14 = predN.sum.N14(1);
    else
        predN_14 = NaN;
    end

    if has_N26
        predN_26 = predN.sum.N26(1);
    else
        predN_26 = NaN;
    end

    % Calculate sample-level misfit and 1-sigma consistency
    misfit_10 = NaN;
    misfit_14 = NaN;
    misfit_26 = NaN;
    misfit_1014ratio = NaN;
    misfit_1026ratio = NaN;

    consistent_N10 = false;
    consistent_N14 = false;
    consistent_N26 = false;

    if has_N10
        misfit_10 = ((predN_10 - data{1}.N10)./data{1}.dN10) .^2;
        consistent_N10 = (predN_10 >= (data{1}.N10 - data{1}.dN10)) && ...
            (predN_10 <= (data{1}.N10 + data{1}.dN10));
    end

    if has_N14
        misfit_14 = ((predN_14 - data{1}.N14)./data{1}.dN14) .^2;
        consistent_N14 = (predN_14 >= (data{1}.N14 - data{1}.dN14)) && ...
            (predN_14 <= (data{1}.N14 + data{1}.dN14));
    end

    if has_N26
        misfit_26 = ((predN_26 - data{1}.N26)./data{1}.dN26) .^2;
        consistent_N26 = (predN_26 >= (data{1}.N26 - data{1}.dN26)) && ...
            (predN_26 <= (data{1}.N26 + data{1}.dN26));
    end

    if has_N10 && has_N14
        pred_ratio = predN_14 ./ predN_10;
        meas_ratio = data{1}.N14 ./ data{1}.N10;
        misfit_1014ratio = (pred_ratio - meas_ratio) .^2;
    end

    if has_N10 && has_N26
        pred_ratio = predN_26 ./ predN_10;
        meas_ratio = data{1}.N26 ./ data{1}.N10;
        misfit_1026ratio = (pred_ratio - meas_ratio) .^2;
    end

    % Export sample-level results
    out.misfit_10 = misfit_10;
    out.misfit_14 = misfit_14;
    out.misfit_26 = misfit_26;
    out.misfit_1014ratio = misfit_1014ratio;
    out.misfit_1026ratio = misfit_1026ratio;

    out.consistent_N10 = consistent_N10;
    out.consistent_N14 = consistent_N14;
    out.consistent_N26 = consistent_N26;

    out.predN_10 = predN_10;
    out.predN_14 = predN_14;
    out.predN_26 = predN_26;

    out.has_N10 = has_N10;
    out.has_N14 = has_N14;
    out.has_N26 = has_N26;

    out.time_exposed = inputs.time_exposed;
    out.time_buried = inputs.time_buried;

    out.start_time_yr = inputs.start_time_yr;
    out.start_time_yr_rounded = inputs.start_time_yr_rounded;
    out.expo_duration_ka = inputs.expo_duration_ka;
    out.expo_duration_ka_rounded = inputs.expo_duration_ka_rounded;

    out.max_cover_depth_m = inputs.max_cover_depth_m;
    out.min_cover_depth_m = inputs.min_cover_depth_m;

    out.frac_buried = inputs.frac_buried;

end


function [time_exposed,time_buried] = get_expbur_times(exposed_or_not)

    if isfield(exposed_or_not,'interval_time') && numel(exposed_or_not.interval_time) == numel(exposed_or_not.logical)
        interval_time = exposed_or_not.interval_time;
        logical_full = logical(exposed_or_not.logical);
        time_exposed = sum(interval_time(logical_full));
        time_buried = sum(interval_time(~logical_full));
    else
        interval_time = exposed_or_not.reduced_interval_time;
        logical_red = logical(exposed_or_not.reduced_logical);
        time_exposed = sum(interval_time(logical_red));
        time_buried = sum(interval_time(~logical_red));
    end

end


function sample_positions_m = get_sample_positions(data,model_inputs)

    if isfield(model_inputs,'sample_positions_m') && ~isempty(model_inputs.sample_positions_m)
        sample_positions_m = model_inputs.sample_positions_m(:)';
        return
    end

    if isfield(model_inputs,'sample_elevations_m') && ~isempty(model_inputs.sample_elevations_m)
        sample_positions_m = model_inputs.sample_elevations_m(:)';
        return
    end

    n = numel(data);
    sample_positions_m = NaN(1,n);

    for i = 1:n

        if isfield(data{i},'position') && ~isempty(data{i}.position)
            sample_positions_m(i) = data{i}.position;
        elseif isfield(data{i},'rel_position') && ~isempty(data{i}.rel_position)
            sample_positions_m(i) = data{i}.rel_position;
        elseif isfield(data{i},'site_elevation_m') && ~isempty(data{i}.site_elevation_m)
            sample_positions_m(i) = data{i}.site_elevation_m;
        elseif isfield(data{i},'elevation') && ~isempty(data{i}.elevation)
            sample_positions_m(i) = data{i}.elevation;
        elseif isfield(data{i},'elev') && ~isempty(data{i}.elev)
            sample_positions_m(i) = data{i}.elev;
        end

    end

    if any(isnan(sample_positions_m))
        error(['Could not determine sample positions for all transect samples. ', ...
            'Provide model_inputs.sample_positions_m, or ensure each data ', ...
            'sample contains a position/elevation field.']);
    end

end


function sample_height_m = get_sample_heights(data,model_inputs)

    n = numel(data);

    if isfield(model_inputs,'sample_height_m') && ~isempty(model_inputs.sample_height_m)
        sample_height_m = model_inputs.sample_height_m;
    elseif isfield(model_inputs,'erratic_height_m') && ~isempty(model_inputs.erratic_height_m)
        sample_height_m = model_inputs.erratic_height_m;
    else
        sample_height_m = zeros(1,n);
    end

    if isscalar(sample_height_m)
        sample_height_m = repmat(sample_height_m,1,n);
    else
        sample_height_m = sample_height_m(:)';
    end

    if numel(sample_height_m) ~= n
        error('sample_height_m / erratic_height_m must be scalar or match the number of transect samples.');
    end

end


function tf = apply_consistency_rule(sample_consistent,sample_has,rule)

    valid = sample_has;

    if ~any(valid)
        tf = false;
        return
    end

    switch lower(rule)

        case 'all'
            tf = all(sample_consistent(valid));

        case 'any2'
            tf = any(sample_consistent(valid)) && numel(find(sample_consistent(valid))) > 1;

        case 'any'
            tf = any(sample_consistent(valid));

        otherwise
            error('consistency_rule must be all, any2 or any.');

    end

end


function value = get_random_or_empty(model_inputs,field_name,n)

    if isfield(model_inputs,field_name) && ~isempty(model_inputs.(field_name))
        value = model_inputs.(field_name)(n);
    else
        value = [];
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

    if isstruct(s) && isfield(s,field_name) && ~isempty(s.(field_name))
        value = s.(field_name);
    end

    if isstring(value)
        value = char(value);
    elseif iscell(value)
        value = value{1};
    end

end
