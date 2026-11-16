%
% out = onestage_transect(data,model_inputs,model_interval,n_iterations)
% out = onestage_transect(data,model_inputs,model_interval,n_iterations,plot_fig)
%
% Computes predicted cosmogenic nuclide concentrations for surface /
% transect samples using a simple one-stage exposure/burial history.
%
% This is the surface/transect equivalent of onestage_core.m. It uses the
% same current generic forward model:
%
%   forward_model_ztCover_101426.m
%
% The function is written first for an elevation / vertical transect, where
% sample position is the sample elevation relative to a common vertical datum
% such as the modern ice surface. In that case, the linear-thinning cover
% history is:
%
%   cover depth = max(0, ice-surface elevation - sample elevation)
%
% A horizontal transect, where position is distance from a modern terminus,
% is conceptually possible but needs an extra model assumption: margin
% position gives exposure/burial timing, but not ice thickness by itself.
%
% model_inputs should normally be prepared by a wrapper such as
% run_onestage.m. User-facing bounds should be in ka or m/ka in the wrapper;
% this function converts to internal years where required.
%
% Required / recommended fields:
%
%   model_inputs.cover_mode              'constant' or 'linear_thinning'
%   model_inputs.final_state             'exposed' or 'buried'
%   model_inputs.transect_type           'vertical' or 'horizontal'
%   model_inputs.rand_start_t            model start time, ka BP
%   model_inputs.density_ice             g cm^-3
%   model_inputs.density_snow            g cm^-3
%   model_inputs.rock_density            g cm^-3
%   model_inputs.fm_options              forward-model options
%
% For vertical linear-thinning mode:
%
%   model_inputs.sample_positions_m      sample elevations, m, same datum as
%                                        initial_ice_surface_m and
%                                        final_ice_surface_m
%   model_inputs.rand_thinning_rate      m/ka
%   model_inputs.rand_thinning_end       ka BP
%   model_inputs.initial_ice_surface_m   highest/oldest ice surface, m
%   model_inputs.final_ice_surface_m     final/modern ice surface, m
%
% Optional:
%
%   model_inputs.rand_snow_depth         snow depth during exposed intervals, m
%   model_inputs.sample_height_m         sample height above ground, m
%                                        (useful for erratics; snow cover is
%                                        reduced by this height)
%   model_inputs.consistency_rule        'all', 'any2' or 'any'
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function out = onestage_transect(data,model_inputs,model_interval,n_iterations,plot_fig)

  % Check inputs
  if (nargin < 4 || nargin > 5)
      error('onestage_transect has wrong number of inputs!');
  end
  if (nargin < 5)
      plot_fig = [];
  end

  % If model time interval (in years) is not specified, use default
  if (nargin < 3) || isempty(model_interval)
      model_interval = 1000;
  end
  if (model_interval ~= 1000 && model_interval ~= 100 && model_interval ~= 10)
      error('model_interval must be 10, 100 or 1000 years!');
  end

  if ~iscell(data)
      error('data must be a cell array of surface/transect sample structures.');
  end


  % Get model settings
  cover_mode = get_fixed_string(model_inputs,'cover_mode','constant');
  cover_mode = normalise_cover_mode(cover_mode);
  model_inputs.cover_mode = cover_mode;

  final_state = get_fixed_string(model_inputs,'final_state','exposed');
  final_state = normalise_final_state(final_state);
  model_inputs.final_state = final_state;

  transect_type = get_fixed_string(model_inputs,'transect_type','vertical');
  transect_type = normalise_transect_type(transect_type);
  model_inputs.transect_type = transect_type;

  consistency_rule = get_fixed_string(model_inputs,'consistency_rule','all');
  consistency_rule = lower(strtrim(consistency_rule));


  % Number of floating parameters. This is used only for a simple reduced
  % chi-squared diagnostic. The raw mean misfits are always retained.
  model_fields = fieldnames(model_inputs);
  n_params = sum(contains(model_fields,'rand'));

  if numel(data) > n_params
      DOF = numel(data)-n_params;
  else
      DOF = [];
  end


  % Set forward-model options. These are normally inferred in run_onestage,
  % but defaults are provided here for safety.
  if isfield(model_inputs,'fm_options') && ~isempty(model_inputs.fm_options)
      fm_options = model_inputs.fm_options;
  else
      fm_options = struct();
  end

  if ~isfield(fm_options,'time_dependent_scaling') || isempty(fm_options.time_dependent_scaling)
      fm_options.time_dependent_scaling = false;
  end
  if ~isfield(fm_options,'time_dependent_cover') || isempty(fm_options.time_dependent_cover)
      fm_options.time_dependent_cover = false;
  end
  if ~isfield(fm_options,'time_dependent_erosion') || isempty(fm_options.time_dependent_erosion)
      fm_options.time_dependent_erosion = false;
  end

  % Time-varying linear cover must use full model-interval resolution
  if strcmpi(cover_mode,'linear_thinning')
      fm_options.time_dependent_cover = true;
      fm_options.use_full_intervals = true;
  elseif ~isfield(fm_options,'use_full_intervals') || isempty(fm_options.use_full_intervals)
      fm_options.use_full_intervals = fm_options.time_dependent_scaling || ...
          fm_options.time_dependent_cover || fm_options.time_dependent_erosion;
  end

  model_inputs.fm_options = fm_options;


  % Get sample positions along the transect.
  % For vertical transects these are elevations relative to the modern ice
  % surface or another shared vertical datum. For horizontal transects these
  % would be distances from a modern terminus.
  sample_positions_m = get_sample_positions(data,model_inputs);

  % Initialise the live figure once, using model sample positions
  if islogical(plot_fig) && isscalar(plot_fig) && plot_fig
      plot_fig = initialise_live_transect_plot(data,transect_type,sample_positions_m);
  end
  model_inputs.sample_positions_m = sample_positions_m;

  sample_height_m = get_sample_heights(data,model_inputs);


  % Calculate for each scenario. Standard MC runs print a short progress
  % message, but MCMC calls this function many times with one scenario at a
  % time, so progress output can be suppressed by model_inputs.suppress_progress.
  if ~isfield(model_inputs,'suppress_progress') || ~model_inputs.suppress_progress
      disp(strcat("Performing ", num2str(n_iterations)," transect simulations..."));
  end

  n_samples = numel(data);

  for n = 1:n_iterations

      % These arrays collect sample-level results for this scenario. They are
      % kept separate so the transect can calculate both sample-by-sample
      % diagnostics and scenario-level consistency fields.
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

          % Get this sample's exposure/burial history and cover depth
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

          % Exposure and cover diagnostics can vary by sample in a transect,
          % especially for vertical/elevation transects.
          out.time_exposed(n,s) = this_fit.time_exposed;
          out.time_buried(n,s) = this_fit.time_buried;

          out.max_cover_depth_m(n,s) = this_fit.max_cover_depth_m;
          out.min_cover_depth_m(n,s) = this_fit.min_cover_depth_m;
          out.sample_position_m(n,s) = sample_positions_m(s);
          out.sample_height_m(n,s) = sample_height_m(s);

          out.start_time_yr(n,s) = this_fit.start_time_yr;
          out.start_time_ka(n,s) = this_fit.start_time_yr ./ 1000;
          out.start_time_yr_rounded(n,s) = this_fit.start_time_yr_rounded;
          out.start_time_ka_rounded(n,s) = this_fit.start_time_yr_rounded ./ 1000;

          out.cover_mode{n,s} = this_fit.cover_mode;
          out.final_state{n,s} = this_fit.final_state;
          out.transect_type{n,s} = this_fit.transect_type;

          out.thinning_rate_mka(n,s) = this_fit.thinning_rate_mka;
          out.thinning_end_ka(n,s) = this_fit.thinning_end_yr ./ 1000;
          out.thinning_end_ka_rounded(n,s) = this_fit.thinning_end_yr_rounded ./ 1000;
          out.initial_ice_surface_m(n,s) = this_fit.initial_ice_surface_m;
          out.final_ice_surface_m(n,s) = this_fit.final_ice_surface_m;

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

      % Sample-level consistency matrices so users can inspect which 
      % sample(s) control the transect fit.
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
  out.model_type = 'onestage';
  out.data_type = 'transect';
  out.cover_mode_global = cover_mode;
  out.transect_type_global = transect_type;
  out.consistency_rule = consistency_rule;

  if ~isfield(model_inputs,'suppress_progress') || ~model_inputs.suppress_progress
      disp('finished.');
  end

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%% Local functions %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function these_inputs = get_sample_iteration_inputs(model_inputs,n,s,sample_position_m,sample_height_m,model_interval)

    cover_mode = model_inputs.cover_mode;
    transect_type = model_inputs.transect_type;
    final_state = model_inputs.final_state;

    these_inputs = struct();

    these_inputs.cover_mode = cover_mode;
    these_inputs.transect_type = transect_type;
    these_inputs.final_state = final_state;

    these_inputs.fm_options = add_inheritance_to_options(model_inputs.fm_options,model_inputs,n);

    these_inputs.density_ice = get_optional_field(model_inputs,'density_ice',0.917);
    these_inputs.density_snow = get_optional_field(model_inputs,'density_snow',0.27);
    these_inputs.rock_density = get_optional_field(model_inputs,'rock_density',2.7);

    these_inputs.cover_type = get_fixed_string(model_inputs,'cover_type','ice');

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


    if strcmpi(cover_mode,'constant')

        % Build a simple one-transition exposure/burial history. This mode
        % does not use transect position unless users later choose to supply
        % position-dependent cover depths.
        [t_exposed_yr,t_buried_yr,diag] = get_constant_durations(model_inputs,n,model_interval);

        these_inputs.exposed_or_not = one_stage_logical( ...
            t_exposed_yr,t_buried_yr,final_state,model_interval);

        these_inputs.start_time_yr = diag.start_time_yr;
        these_inputs.start_time_yr_rounded = diag.start_time_yr_rounded;
        these_inputs.exposure_duration_yr = diag.exposure_duration_yr;
        these_inputs.burial_duration_yr = diag.burial_duration_yr;
        these_inputs.exposure_duration_yr_rounded = diag.exposure_duration_yr_rounded;
        these_inputs.burial_duration_yr_rounded = diag.burial_duration_yr_rounded;
        these_inputs.duration_truncated = diag.duration_truncated;

        % Constant cover during buried intervals. Default is 250 m ice.
        cover_depth_m = get_random_or_fixed_cover(model_inputs,n,250);
        these_inputs.cover_depth_m = cover_depth_m;

        [cover_depth_cm,cover_density] = build_constant_cover( ...
            these_inputs.exposed_or_not,these_inputs,model_interval);

        these_inputs.cover.z_cm = cover_depth_cm;
        these_inputs.cover.density = cover_density;

        these_inputs.max_cover_depth_m = max(cover_depth_cm)./100;
        these_inputs.min_cover_depth_m = min(cover_depth_cm)./100;

        these_inputs.thinning_rate_mka = NaN;
        these_inputs.thinning_end_yr = NaN;
        these_inputs.thinning_end_yr_rounded = NaN;
        these_inputs.initial_ice_surface_m = NaN;
        these_inputs.final_ice_surface_m = NaN;


    elseif strcmpi(cover_mode,'linear_thinning')

        if strcmpi(transect_type,'horizontal')
            error(['Horizontal-transect linear histories are not implemented yet. ', ...
                'A margin-position history can define exposure timing, but an ', ...
                'additional assumption is needed to convert that to ice/snow ', ...
                'cover thickness.']);
        end

        % Vertical/elevation transect. The sample position is interpreted as
        % elevation relative to the same datum as the ice-surface history.
        start_time_yr = get_required_random(model_inputs,'rand_start_t',n) .* 1000;
        thinning_rate_mka = get_required_random(model_inputs,'rand_thinning_rate',n);
        thinning_end_yr = get_required_random(model_inputs,'rand_thinning_end',n) .* 1000;

        initial_ice_surface_m = get_random_or_fixed_initial_surface(model_inputs,n,sample_position_m);
        final_ice_surface_m = get_optional_field(model_inputs,'final_ice_surface_m',0);

        ice_hist = linear_ice_surface_history( ...
            start_time_yr,thinning_rate_mka,thinning_end_yr, ...
            initial_ice_surface_m,model_interval, ...
            'final_ice_surface_m',final_ice_surface_m, ...
            'sample_elevation_m',sample_position_m);

        these_inputs.exposed_or_not = ice_hist.exposed_or_not;
        these_inputs.cover.z_cm = ice_hist.cover_depth_interval_cm;
        these_inputs.cover.density = ones(size(these_inputs.cover.z_cm)) .* these_inputs.density_ice;

        % Add snow cover during exposed/ice-free intervals, if requested
        if ~isempty(these_inputs.snow_depth_m)
            icefree_logical = logical(ice_hist.exposed_or_not.logical(1:end-1));
            these_inputs.cover.z_cm(icefree_logical) = these_inputs.snow_depth_m .* 100;
            these_inputs.cover.density(icefree_logical) = these_inputs.density_snow;
        end

        these_inputs.start_time_yr = start_time_yr;
        these_inputs.start_time_yr_rounded = ice_hist.start_time_yr_rounded;
        these_inputs.exposure_duration_yr = ice_hist.exposed_or_not.time_exposed;
        these_inputs.burial_duration_yr = ice_hist.exposed_or_not.time_buried;
        these_inputs.exposure_duration_yr_rounded = ice_hist.exposed_or_not.time_exposed;
        these_inputs.burial_duration_yr_rounded = ice_hist.exposed_or_not.time_buried;
        these_inputs.duration_truncated = false;

        these_inputs.cover_depth_m = NaN;
        these_inputs.max_cover_depth_m = max(these_inputs.cover.z_cm)./100;
        these_inputs.min_cover_depth_m = min(these_inputs.cover.z_cm)./100;

        these_inputs.thinning_rate_mka = thinning_rate_mka;
        these_inputs.thinning_end_yr = thinning_end_yr;
        these_inputs.thinning_end_yr_rounded = ice_hist.thinning_end_yr_rounded;
        these_inputs.initial_ice_surface_m = initial_ice_surface_m;
        these_inputs.final_ice_surface_m = final_ice_surface_m;

    else

        error('Unsupported cover_mode.');

    end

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

    % Calculate predicted concentrations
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

    out.time_exposed = inputs.exposed_or_not.time_exposed;
    out.time_buried = inputs.exposed_or_not.time_buried;

    out.start_time_yr = inputs.start_time_yr;
    out.start_time_yr_rounded = inputs.start_time_yr_rounded;

    out.cover_mode = inputs.cover_mode;
    out.final_state = inputs.final_state;
    out.transect_type = inputs.transect_type;

    out.max_cover_depth_m = inputs.max_cover_depth_m;
    out.min_cover_depth_m = inputs.min_cover_depth_m;

    out.thinning_rate_mka = inputs.thinning_rate_mka;
    out.thinning_end_yr = inputs.thinning_end_yr;
    out.thinning_end_yr_rounded = inputs.thinning_end_yr_rounded;
    out.initial_ice_surface_m = inputs.initial_ice_surface_m;
    out.final_ice_surface_m = inputs.final_ice_surface_m;

end


function [cover_depth_cm,cover_density] = build_constant_cover(exposed_or_not,inputs,model_interval)

    % Full intervals are needed for time-dependent scaling/cover/erosion; 
    % reduced intervals are faster for constant cover.
    if inputs.fm_options.use_full_intervals
        cover_logical = exposed_or_not.logical(1:end-1);
    else
        cover_logical = exposed_or_not.reduced_logical;
    end

    buried_logical = ~logical(cover_logical);

    cover_depth_cm = zeros(size(cover_logical));
    cover_density = zeros(size(cover_logical));

    cover_depth_cm(buried_logical) = inputs.cover_depth_m .* 100;
    cover_density(buried_logical) = cover_density_from_type(inputs.cover_type,inputs);

    if ~isempty(inputs.snow_depth_m)
        exposed_logical = logical(cover_logical);
        cover_depth_cm(exposed_logical) = inputs.snow_depth_m .* 100;
        cover_density(exposed_logical) = inputs.density_snow;
    end

end


function [t_exposed_yr,t_buried_yr,diag] = get_constant_durations(model_inputs,n,model_interval)

    final_state = model_inputs.final_state;

    exposure_duration_ka = [];
    burial_duration_ka = [];
    start_time_ka = [];

    if isfield(model_inputs,'rand_start_t')
        start_time_ka = model_inputs.rand_start_t(n);
    end

    if isfield(model_inputs,'rand_exposure_duration')
        exposure_duration_ka = model_inputs.rand_exposure_duration(n);
    end

    if isfield(model_inputs,'rand_burial_duration')
        burial_duration_ka = model_inputs.rand_burial_duration(n);
    end

    if isfield(model_inputs,'rand_final_duration')
        if strcmpi(final_state,'exposed')
            exposure_duration_ka = model_inputs.rand_final_duration(n);
        else
            burial_duration_ka = model_inputs.rand_final_duration(n);
        end
    end

    if isempty(start_time_ka)
        if ~isempty(exposure_duration_ka) && ~isempty(burial_duration_ka)
            start_time_ka = exposure_duration_ka + burial_duration_ka;
        else
            error('Constant-cover mode requires rand_start_t or both state durations.');
        end
    end

    if isempty(exposure_duration_ka) && isempty(burial_duration_ka)
        error('Constant-cover mode requires exposure, burial, or final-state duration.');
    end

    if isempty(exposure_duration_ka)
        exposure_duration_ka = start_time_ka - burial_duration_ka;
    end

    if isempty(burial_duration_ka)
        burial_duration_ka = start_time_ka - exposure_duration_ka;
    end

    % Prevent negative durations if sampled final duration exceeds start
    % time. This should be uncommon when sensible bounds are used, but the
    % model should fail safely.
    duration_truncated = false;

    if exposure_duration_ka < 0
        exposure_duration_ka = 0;
        duration_truncated = true;
    end

    if burial_duration_ka < 0
        burial_duration_ka = 0;
        duration_truncated = true;
    end

    % Convert to years and round to the model interval actually used by the
    % forward model.
    exposure_duration_yr = exposure_duration_ka .* 1000;
    burial_duration_yr = burial_duration_ka .* 1000;
    start_time_yr = start_time_ka .* 1000;

    t_exposed_yr = round(exposure_duration_yr ./ model_interval) .* model_interval;
    t_buried_yr = round(burial_duration_yr ./ model_interval) .* model_interval;
    start_time_yr_rounded = t_exposed_yr + t_buried_yr;

    diag.start_time_yr = start_time_yr;
    diag.start_time_yr_rounded = start_time_yr_rounded;
    diag.exposure_duration_yr = exposure_duration_yr;
    diag.burial_duration_yr = burial_duration_yr;
    diag.exposure_duration_yr_rounded = t_exposed_yr;
    diag.burial_duration_yr_rounded = t_buried_yr;
    diag.duration_truncated = duration_truncated;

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


function density = cover_density_from_type(cover_type,inputs)

    cover_type = get_fixed_string(struct('cover_type',cover_type),'cover_type','ice');
    cover_type = lower(strtrim(cover_type));

    switch cover_type
        case 'ice'
            density = inputs.density_ice;
        case 'snow'
            density = inputs.density_snow;
        case 'rock'
            density = inputs.rock_density;
        otherwise
            error('cover_type must be ice, snow or rock.');
    end

end


function cover_depth_m = get_random_or_fixed_cover(model_inputs,n,default_value)

    if isfield(model_inputs,'rand_cover_depth')
        cover_depth_m = model_inputs.rand_cover_depth(n);
    elseif isfield(model_inputs,'cover_depth_m') && ~isempty(model_inputs.cover_depth_m)
        cover_depth_m = model_inputs.cover_depth_m;
    elseif isfield(model_inputs,'ice_cover_depth_m') && ~isempty(model_inputs.ice_cover_depth_m)
        cover_depth_m = model_inputs.ice_cover_depth_m;
    else
        cover_depth_m = default_value;
    end

end


function initial_ice_surface_m = get_random_or_fixed_initial_surface(model_inputs,n,sample_position_m)

    if isfield(model_inputs,'rand_initial_ice_surface')
        initial_ice_surface_m = model_inputs.rand_initial_ice_surface(n);
    elseif isfield(model_inputs,'initial_ice_surface_m') && ~isempty(model_inputs.initial_ice_surface_m)
        initial_ice_surface_m = model_inputs.initial_ice_surface_m;
    else
        % Default to 100 m above the highest supplied sample position
        if isfield(model_inputs,'sample_positions_m') && ~isempty(model_inputs.sample_positions_m)
            initial_ice_surface_m = max(model_inputs.sample_positions_m) + 100;
        else
            initial_ice_surface_m = sample_position_m + 100;
        end
    end

end


function value = get_required_random(model_inputs,field_name,n)

    if ~isfield(model_inputs,field_name) || isempty(model_inputs.(field_name))
        error('Required random parameter %s is missing.',field_name);
    end

    value = model_inputs.(field_name)(n);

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


function mode = normalise_cover_mode(mode)

    if isstring(mode)
        mode = char(mode);
    elseif iscell(mode)
        mode = mode{1};
    end

    mode = lower(strtrim(mode));

    if strcmp(mode,'linear') || strcmp(mode,'linear-thinning') || strcmp(mode,'linear thinning')
        mode = 'linear_thinning';
    elseif strcmp(mode,'constant_cover') || strcmp(mode,'constant-cover')
        mode = 'constant';
    end

    if ~strcmp(mode,'constant') && ~strcmp(mode,'linear_thinning')
        error('cover_mode must be constant or linear_thinning.');
    end

end


function state = normalise_final_state(state)

    if isstring(state)
        state = char(state);
    elseif iscell(state)
        state = state{1};
    end

    state = lower(strtrim(state));

    if strcmp(state,'exposure')
        state = 'exposed';
    elseif strcmp(state,'burial')
        state = 'buried';
    end

    if ~strcmp(state,'exposed') && ~strcmp(state,'buried')
        error('final_state must be exposed or buried.');
    end

end


function transect_type = normalise_transect_type(transect_type)

    if isstring(transect_type)
        transect_type = char(transect_type);
    elseif iscell(transect_type)
        transect_type = transect_type{1};
    end

    transect_type = lower(strtrim(transect_type));

    if strcmp(transect_type,'elevation') || strcmp(transect_type,'elevational') || ...
            strcmp(transect_type,'altitude') || strcmp(transect_type,'vertical_transect')
        transect_type = 'vertical';
    elseif strcmp(transect_type,'distance') || strcmp(transect_type,'margin') || ...
            strcmp(transect_type,'terminus') || strcmp(transect_type,'horizontal_transect')
        transect_type = 'horizontal';
    end

    if ~strcmp(transect_type,'vertical') && ~strcmp(transect_type,'horizontal')
        error('transect_type must be vertical or horizontal.');
    end

end
