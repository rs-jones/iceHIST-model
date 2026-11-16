%
% out = onestage_core(data,model_inputs,model_interval,n_iterations)
% out = onestage_core(data,model_inputs,model_interval,n_iterations,plot_fig)
%
% Computes predicted cosmogenic nuclide concentrations for a bedrock core
% using a simple one-stage exposure/burial history.
%
% This is the one-stage equivalent of periods_core.m and timeseries_core.m
% in the updated model family. The exposure/burial history is deliberately
% simple, but the downstream concentration calculation uses the current
% generic forward model:
%
%   forward_model_ztCover_101426.m
%
% so this core engine inherits the reference-model handling of:
%
%   - 10Be, 14C and 26Al;
%   - arbitrary nuclide combinations;
%   - nuclide-specific combined-sample geometry;
%   - time-dependent scaling, if requested;
%   - corrected subaerial/subglacial erosion accounting;
%   - NaN output for absent nuclides.
%
% Two cover-history modes are supported:
%
%   cover_mode = 'constant'
%       A simple one-transition history is generated using
%       one_stage_logical.m. A constant cover depth is applied during buried
%       intervals. Optional snow cover can be applied during exposed
%       intervals.
%
%   cover_mode = 'linear_thinning'
%       A time-varying cover depth is generated using
%       linear_ice_surface_history.m. This is useful where a simple linear
%       ice-surface lowering history is preferred over a constant burial
%       cover depth. Because cover changes through time, the forward model
%       is forced to use full model-interval resolution.
%
% model_inputs should be prepared by a wrapper such as run_onestage.m. This
% function assumes random parameter arrays are already present. User-facing
% bounds should be in ka or m/ka in the wrapper; this function converts to
% internal years where required.
%
% Common required / recommended fields:
%
%   model_inputs.cover_mode              'constant' or 'linear_thinning'
%   model_inputs.final_state             'exposed' or 'buried'
%   model_inputs.rand_start_t            model start time, ka BP
%   model_inputs.density_ice             g cm^-3
%   model_inputs.density_snow            g cm^-3
%   model_inputs.rock_density            g cm^-3
%   model_inputs.fm_options              forward-model options
%
% Constant-cover random fields can be supplied in either of two ways:
%
%   Preferred direct-duration form:
%       rand_exposure_duration           exposure duration, ka
%       rand_burial_duration             burial duration, ka
%
%   Alternative start/final-duration form:
%       rand_start_t                     model start time, ka
%       rand_final_duration              duration of final state, ka
%
%   If final_state = 'exposed', rand_final_duration is exposure duration.
%   If final_state = 'buried',  rand_final_duration is burial duration.
%
% Constant-cover optional fields:
%
%   rand_cover_depth                     cover depth during burial, m
%   cover_depth_m                        fixed cover depth during burial, m
%   cover_type                           'ice', 'snow' or 'rock'
%   rand_snow_depth                      snow depth during exposed intervals, m
%
% Linear-thinning random fields:
%
%   rand_start_t                         model start time, ka BP
%   rand_thinning_rate                   thinning rate, m/ka
%   rand_thinning_end                    time thinning ends, ka BP
%
% Linear-thinning optional fields:
%
%   initial_ice_surface_m                oldest/highest ice surface, m
%   rand_initial_ice_surface             sampled oldest/highest ice surface, m
%   final_ice_surface_m                  final/modern ice surface, m
%   site_elevation                       core-site elevation in same datum, m
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function out = onestage_core(data,model_inputs,model_interval,n_iterations,plot_fig)

  % Check inputs
  if (nargin < 4 || nargin > 5)
      error('onestage_core has wrong number of inputs!');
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
      error('data must be a cell array of core sample/model-datum structures.');
  end

  % Get model inputs
  model_fields = fieldnames(model_inputs);
  n_params = sum(contains(model_fields,'rand')); % Number of floating model parameters

  if numel(data) > n_params
      DOF = numel(data)-n_params;
  else
      DOF = [];
  end


  % Set forward-model options. These are normally inferred in run_onestage
  % using infer_fm_options.m, but defaults are provided here for safety.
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

  cover_mode = get_fixed_string(model_inputs,'cover_mode','constant');
  if strcmpi(cover_mode,'linear') || strcmpi(cover_mode,'linear-thinning')
      cover_mode = 'linear_thinning';
  end
  if strcmpi(cover_mode,'constant_cover')
      cover_mode = 'constant';
  end

  % Time-varying cover from the linear thinning model must be calculated at
  % full model-interval resolution. Constant cover can still use full
  % intervals if time-dependent scaling or time-dependent erosion is enabled.
  if strcmpi(cover_mode,'linear_thinning')
      fm_options.time_dependent_cover = true;
      fm_options.use_full_intervals = true;
  elseif ~isfield(fm_options,'use_full_intervals') || isempty(fm_options.use_full_intervals)
      fm_options.use_full_intervals = fm_options.time_dependent_scaling || ...
          fm_options.time_dependent_cover || fm_options.time_dependent_erosion;
  end

  model_inputs.fm_options = fm_options;
  model_inputs.cover_mode = cover_mode;


  % Calculate for each scenario
  if ~isfield(model_inputs,'suppress_progress') || ~model_inputs.suppress_progress
      disp(strcat("Performing ", num2str(n_iterations)," simulations..."));
  end

  for n = 1:n_iterations

      % Get model inputs for this iteration
      these_inputs = get_iteration_inputs(model_inputs,n,data);


      % Calculate predicted concentrations and misfit
      these_misfits = fit_core(data,these_inputs,model_interval,plot_fig);


      % Store raw mean misfits
      out.misfit_1014(n) = these_misfits.misfit_1014;
      out.misfit_1026(n) = these_misfits.misfit_1026;
      out.misfit_10(n) = these_misfits.misfit_10;
      out.misfit_14(n) = these_misfits.misfit_14;
      out.misfit_26(n) = these_misfits.misfit_26;
      out.misfit_1014ratio(n) = these_misfits.misfit_1014ratio;
      out.misfit_1026ratio(n) = these_misfits.misfit_1026ratio;

      % Calculate reduced chi squared from mean misfits when there are
      % enough data rows for the number of floating parameters
      if ~isempty(DOF)
          out.rChi2_1014(n) = these_misfits.misfit_1014 ./ DOF;
          out.rChi2_1026(n) = these_misfits.misfit_1026 ./ DOF;
          out.rChi2_10(n) = these_misfits.misfit_10 ./ DOF;
          out.rChi2_14(n) = these_misfits.misfit_14 ./ DOF;
          out.rChi2_26(n) = these_misfits.misfit_26 ./ DOF;
          out.rChi2_1014ratio(n) = these_misfits.misfit_1014ratio ./ DOF;
          out.rChi2_1026ratio(n) = these_misfits.misfit_1026ratio ./ DOF;
      else
          out.rChi2_1014(n) = NaN;
          out.rChi2_1026(n) = NaN;
          out.rChi2_10(n) = NaN;
          out.rChi2_14(n) = NaN;
          out.rChi2_26(n) = NaN;
          out.rChi2_1014ratio(n) = NaN;
          out.rChi2_1026ratio(n) = NaN;
      end

      % Store consistency flags
      out.consistent_N10(n) = these_misfits.consistent_N10;
      out.consistent_N14(n) = these_misfits.consistent_N14;
      out.consistent_N26(n) = these_misfits.consistent_N26;
      out.consistent_1014(n) = these_misfits.consistent_1014;
      out.consistent_1026(n) = these_misfits.consistent_1026;

      % Store predicted nuclide concentrations
      out.predN_10(n,:) = these_misfits.predN_10;
      out.predN_14(n,:) = these_misfits.predN_14;
      out.predN_26(n,:) = these_misfits.predN_26;

      % Store exposure-history diagnostics
      out.time_exposed(n) = these_misfits.time_exposed;
      out.time_buried(n) = these_misfits.time_buried;
      out.start_time_ka(n) = these_misfits.start_time_ka;
      out.start_time_yr(n) = these_misfits.start_time_yr;
      out.start_time_ka_rounded(n) = these_misfits.start_time_ka_rounded;
      out.start_time_yr_rounded(n) = these_misfits.start_time_yr_rounded;
      out.exposure_duration_ka(n) = these_misfits.exposure_duration_ka;
      out.burial_duration_ka(n) = these_misfits.burial_duration_ka;
      out.exposure_duration_ka_rounded(n) = these_misfits.exposure_duration_ka_rounded;
      out.burial_duration_ka_rounded(n) = these_misfits.burial_duration_ka_rounded;
      out.duration_truncated(n) = these_misfits.duration_truncated;

      % Store cover / ice-history diagnostics
      out.cover_depth_m(n) = these_misfits.cover_depth_m;
      out.snow_depth_m(n) = these_misfits.snow_depth_m;
      out.max_cover_depth_m(n) = these_misfits.max_cover_depth_m;
      out.min_cover_depth_m(n) = these_misfits.min_cover_depth_m;

      out.cover_mode{n} = these_misfits.cover_mode;
      out.final_state{n} = these_misfits.final_state;

      out.thinning_rate_mka(n) = these_misfits.thinning_rate_mka;
      out.thinning_end_ka(n) = these_misfits.thinning_end_ka;
      out.thinning_end_ka_rounded(n) = these_misfits.thinning_end_ka_rounded;
      out.initial_ice_surface_m(n) = these_misfits.initial_ice_surface_m;
      out.final_ice_surface_m(n) = these_misfits.final_ice_surface_m;
      out.site_elevation_m(n) = these_misfits.site_elevation_m;

  end

  out = add_formal_fit_to_results(out,data,model_inputs);

out.data = data;
  out.model_interval = model_interval;
  out.n_iterations = n_iterations;
  out.DOF = DOF;
  out.fm_options = fm_options;
  out.model_inputs = model_inputs;

  if ~isfield(model_inputs,'suppress_progress') || ~model_inputs.suppress_progress
      disp('finished.');
  end


%%%%%%%%%%%%%%%%% Function to predict core concentrations %%%%%%%%%%%%%%%%%

    function out = fit_core(data,inputs,model_interval,plot_fig)

        % Generate exposure/burial history and cover depth history
        %
        % Constant-cover mode:
        %   one_stage_logical defines exposure/burial state; cover is a
        %   constant depth during buried intervals.
        %
        % Linear-thinning mode:
        %   linear_ice_surface_history defines both exposure/burial state
        %   and time-varying cover depth.
        [this_exposed_or_not,cover,scenario_diag,fm_options_this] = ...
            build_history_and_cover(inputs,model_interval);


        % Convert user-facing erosion inputs to mass-depth erosion rates
        % before calling the forward model
        %
        % User-facing erosion rates are assumed to be in mm/ka.
        % Convert to g cm^-2 yr^-1:
        %
        %   mm/ka * 0.1 cm/mm / 1000 yr/ka * rock density
        %
        % The forward model then accounts for cumulative subaerial and
        % subglacial erosion in the surviving-material reference frame.
        ee.e_expo = 0; % Erosion rate during exposure
        ee.e_bur = 0;  % Erosion rate during burial

        if isfield(inputs,'subaerial_ero_rate') && ~isempty(inputs.subaerial_ero_rate)
            if ~isfield(inputs,'rock_density') || isempty(inputs.rock_density)
                error('rock_density is required when subaerial erosion is modelled.');
            end
            ee.e_expo = inputs.subaerial_ero_rate .* 0.1 ./ 1000 .* inputs.rock_density;
        end

        if isfield(inputs,'subglacial_ero_rate') && ~isempty(inputs.subglacial_ero_rate)
            if ~isfield(inputs,'rock_density') || isempty(inputs.rock_density)
                error('rock_density is required when subglacial erosion is modelled.');
            end
            ee.e_bur = inputs.subglacial_ero_rate .* 0.1 ./ 1000 .* inputs.rock_density;
        end


        % Add optional inherited / initial nuclide inventories for this scenario
        fm_options_this = add_inheritance_to_options(fm_options_this,model_inputs,n);

        % Calculate predicted concentrations
        predN = forward_model_ztCover_101426(this_exposed_or_not,data,cover,ee,fm_options_this);


        % Determine which nuclides were predicted for each model datum.
        % The forward model returns NaN for absent nuclides.
        n_data = numel(data);
        logical_N10 = false(1,n_data);
        logical_N14 = false(1,n_data);
        logical_N26 = false(1,n_data);
        nuclides = [];

        if isfield(predN.sum,'N10') && any(~isnan(predN.sum.N10))
            logical_N10 = ~isnan(predN.sum.N10);
            nuclides(end+1) = 10;
        end

        if isfield(predN.sum,'N14') && any(~isnan(predN.sum.N14))
            logical_N14 = ~isnan(predN.sum.N14);
            nuclides(end+1) = 14;
        end

        if isfield(predN.sum,'N26') && any(~isnan(predN.sum.N26))
            logical_N26 = ~isnan(predN.sum.N26);
            nuclides(end+1) = 26;
        end

        logical_101426 = [logical_N10;logical_N14;logical_N26];

        if isfield(predN.sum,'N10')
            pred_sum_N10 = predN.sum.N10;
        else
            pred_sum_N10 = NaN(1,n_data);
        end

        if isfield(predN.sum,'N14')
            pred_sum_N14 = predN.sum.N14;
        else
            pred_sum_N14 = NaN(1,n_data);
        end

        if isfield(predN.sum,'N26')
            pred_sum_N26 = predN.sum.N26;
        else
            pred_sum_N26 = NaN(1,n_data);
        end


        % Calculate misfit
        misfits_10 = NaN(1,n_data);
        misfits_14 = NaN(1,n_data);
        misfits_26 = NaN(1,n_data);
        misfits_1014ratio = NaN(1,n_data);
        misfits_1026ratio = NaN(1,n_data);

        consistent_N10 = false(1,n_data);
        consistent_N14 = false(1,n_data);
        consistent_N26 = false(1,n_data);

        for i = 1:n_data

            if logical_N10(i)
                misfits_10(i) = ((pred_sum_N10(i) - data{i}.N10)./data{i}.dN10) .^2;
                consistent_N10(i) = (pred_sum_N10(i) >= (data{i}.N10 - data{i}.dN10)) && ...
                    (pred_sum_N10(i) <= (data{i}.N10 + data{i}.dN10));
            end

            if logical_N14(i)
                misfits_14(i) = ((pred_sum_N14(i) - data{i}.N14)./data{i}.dN14) .^2;
                consistent_N14(i) = (pred_sum_N14(i) >= (data{i}.N14 - data{i}.dN14)) && ...
                    (pred_sum_N14(i) <= (data{i}.N14 + data{i}.dN14));
            end

            if logical_N26(i)
                misfits_26(i) = ((pred_sum_N26(i) - data{i}.N26)./data{i}.dN26) .^2;
                consistent_N26(i) = (pred_sum_N26(i) >= (data{i}.N26 - data{i}.dN26)) && ...
                    (pred_sum_N26(i) <= (data{i}.N26 + data{i}.dN26));
            end

            % Ratio metrics to be used as diagnostics
            if logical_N10(i) && logical_N14(i)
                pred_ratio = pred_sum_N14(i)./pred_sum_N10(i);
                meas_ratio = data{i}.N14./data{i}.N10;
                misfits_1014ratio(i) = (pred_ratio - meas_ratio) .^2;
            end

            if logical_N10(i) && logical_N26(i)
                pred_ratio = pred_sum_N26(i)./pred_sum_N10(i);
                meas_ratio = data{i}.N26./data{i}.N10;
                misfits_1026ratio(i) = (pred_ratio - meas_ratio) .^2;
            end

        end


        % Mean misfits. Combined nuclide metrics are only calculated when
        % both nuclides are present in at least one model datum.
        out.misfit_10 = mean(misfits_10,'omitnan');
        out.misfit_14 = mean(misfits_14,'omitnan');
        out.misfit_26 = mean(misfits_26,'omitnan');

        if any(logical_N10) && any(logical_N14)
            out.misfit_1014 = mean([misfits_10,misfits_14],'omitnan');
            out.misfit_1014ratio = mean(misfits_1014ratio,'omitnan');
        else
            out.misfit_1014 = NaN;
            out.misfit_1014ratio = NaN;
        end

        if any(logical_N10) && any(logical_N26)
            out.misfit_1026 = mean([misfits_10,misfits_26],'omitnan');
            out.misfit_1026ratio = mean(misfits_1026ratio,'omitnan');
        else
            out.misfit_1026 = NaN;
            out.misfit_1026ratio = NaN;
        end

        % A scenario is consistent when every measured concentration of a
        % nuclide falls within its 1-sigma uncertainty interval.
        measured_10 = cellfun(@(s) isfield(s,'nuclide10') && logical(s.nuclide10),data);
        measured_14 = cellfun(@(s) isfield(s,'nuclide14') && logical(s.nuclide14),data);
        measured_26 = cellfun(@(s) isfield(s,'nuclide26') && logical(s.nuclide26),data);
        out.consistent_N10 = any(measured_10) && all(consistent_N10(measured_10));
        out.consistent_N14 = any(measured_14) && all(consistent_N14(measured_14));
        out.consistent_N26 = any(measured_26) && all(consistent_N26(measured_26));
        out.consistent_1014 = out.consistent_N10 && out.consistent_N14;
        out.consistent_1026 = out.consistent_N10 && out.consistent_N26;

        % Predicted concentrations
        out.predN_10 = pred_sum_N10;
        out.predN_14 = pred_sum_N14;
        out.predN_26 = pred_sum_N26;

        % Exposure-history diagnostics
        out.time_exposed = this_exposed_or_not.time_exposed;
        out.time_buried = this_exposed_or_not.time_buried;

        out.start_time_yr = scenario_diag.start_time_yr;
        out.start_time_ka = scenario_diag.start_time_yr ./ 1000;
        out.start_time_yr_rounded = scenario_diag.start_time_yr_rounded;
        out.start_time_ka_rounded = scenario_diag.start_time_yr_rounded ./ 1000;

        out.exposure_duration_ka = scenario_diag.exposure_duration_yr ./ 1000;
        out.burial_duration_ka = scenario_diag.burial_duration_yr ./ 1000;
        out.exposure_duration_ka_rounded = scenario_diag.exposure_duration_yr_rounded ./ 1000;
        out.burial_duration_ka_rounded = scenario_diag.burial_duration_yr_rounded ./ 1000;
        out.duration_truncated = scenario_diag.duration_truncated;

        out.cover_mode = scenario_diag.cover_mode;
        out.final_state = scenario_diag.final_state;

        out.cover_depth_m = scenario_diag.cover_depth_m;
        out.snow_depth_m = scenario_diag.snow_depth_m;
        out.max_cover_depth_m = scenario_diag.max_cover_depth_m;
        out.min_cover_depth_m = scenario_diag.min_cover_depth_m;

        out.thinning_rate_mka = scenario_diag.thinning_rate_mka;
        out.thinning_end_ka = scenario_diag.thinning_end_yr ./ 1000;
        out.thinning_end_ka_rounded = scenario_diag.thinning_end_yr_rounded ./ 1000;
        out.initial_ice_surface_m = scenario_diag.initial_ice_surface_m;
        out.final_ice_surface_m = scenario_diag.final_ice_surface_m;
        out.site_elevation_m = scenario_diag.site_elevation_m;


        if ~isempty(plot_fig)

            % Update the exposure/burial time-series for this scenario
            ts_plot = plot_expbur_time(this_exposed_or_not,plot_fig);

            % Update predicted concentrations for the same scenario
            hold(plot_fig(2),'on');
            plot_core_concs_pred(data,plot_fig,predN.sum,nuclides,logical_101426,[]);

            % Update the exposure/burial periods below the time-series
            plot_ExpBur(this_exposed_or_not,ts_plot,plot_fig);

            drawnow;

        end

    end

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%% Local functions %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function inputs = get_iteration_inputs(model_inputs,n,data)

    inputs = struct();

    inputs.cover_mode = get_fixed_string(model_inputs,'cover_mode','constant');
    if strcmpi(inputs.cover_mode,'linear') || strcmpi(inputs.cover_mode,'linear-thinning')
        inputs.cover_mode = 'linear_thinning';
    elseif strcmpi(inputs.cover_mode,'constant_cover')
        inputs.cover_mode = 'constant';
    end

    inputs.final_state = get_fixed_string(model_inputs,'final_state','exposed');
    if strcmpi(inputs.final_state,'exposure')
        inputs.final_state = 'exposed';
    elseif strcmpi(inputs.final_state,'burial')
        inputs.final_state = 'buried';
    end

    if ~strcmpi(inputs.final_state,'exposed') && ~strcmpi(inputs.final_state,'buried')
        error('model_inputs.final_state must be exposed or buried.');
    end

    % Densities
    if isfield(model_inputs,'density_ice') && ~isempty(model_inputs.density_ice)
        inputs.density_ice = model_inputs.density_ice;
    else
        inputs.density_ice = 0.917;
    end

    if isfield(model_inputs,'density_snow') && ~isempty(model_inputs.density_snow)
        inputs.density_snow = model_inputs.density_snow;
    else
        inputs.density_snow = 0.27;
    end

    if isfield(model_inputs,'rock_density') && ~isempty(model_inputs.rock_density)
        inputs.rock_density = model_inputs.rock_density;
    elseif isfield(model_inputs,'density_rock') && ~isempty(model_inputs.density_rock)
        inputs.rock_density = model_inputs.density_rock;
    else
        inputs.rock_density = [];
    end

    % Forward-model options
    if isfield(model_inputs,'fm_options') && ~isempty(model_inputs.fm_options)
        inputs.fm_options = model_inputs.fm_options;
    else
        inputs.fm_options = struct();
    end

    % Optional snow and erosion parameters
    inputs.snow_depth = get_rand_value(model_inputs, ...
        {'rand_snow_depth','rand_snow_cover_depth'},n,[]);

    inputs.subaerial_ero_rate = get_rand_value(model_inputs, ...
        {'rand_subaerial_ero','rand_subaerial_erosion','rand_subaerial_erosion_rate'},n,[]);

    inputs.subglacial_ero_rate = get_rand_value(model_inputs, ...
        {'rand_subglacial_ero','rand_subglacial_erosion','rand_subglacial_erosion_rate'},n,[]);

    % Constant-cover fields
    inputs.cover_depth_m = get_rand_value(model_inputs, ...
        {'rand_cover_depth','rand_ice_cover_depth','rand_burial_cover_depth'},n,[]);

    if isempty(inputs.cover_depth_m)
        if isfield(model_inputs,'cover_depth_m') && ~isempty(model_inputs.cover_depth_m)
            inputs.cover_depth_m = model_inputs.cover_depth_m;
        elseif isfield(model_inputs,'ice_cover_depth_m') && ~isempty(model_inputs.ice_cover_depth_m)
            inputs.cover_depth_m = model_inputs.ice_cover_depth_m;
        else
            inputs.cover_depth_m = 250; % Default burial ice thickness, m
        end
    end

    inputs.cover_type = get_fixed_string(model_inputs,'cover_type','ice');

    % Linear-thinning fields
    inputs.thinning_rate_mka = get_rand_value(model_inputs, ...
        {'rand_thinning_rate','rand_thinning_rate_mka'},n,NaN);

    inputs.thinning_end_ka = get_rand_value(model_inputs, ...
        {'rand_thinning_end','rand_thinning_end_ka'},n,NaN);

    inputs.initial_ice_surface_m = get_rand_value(model_inputs, ...
        {'rand_initial_ice_surface','rand_initial_ice_surface_m'},n,[]);

    if isempty(inputs.initial_ice_surface_m)
        if isfield(model_inputs,'initial_ice_surface_m') && ~isempty(model_inputs.initial_ice_surface_m)
            inputs.initial_ice_surface_m = model_inputs.initial_ice_surface_m;
        else
            inputs.initial_ice_surface_m = 250; % Site-relative default, m
        end
    end

    if isfield(model_inputs,'final_ice_surface_m') && ~isempty(model_inputs.final_ice_surface_m)
        inputs.final_ice_surface_m = model_inputs.final_ice_surface_m;
    else
        inputs.final_ice_surface_m = 0;
    end

    if isfield(model_inputs,'site_elevation') && ~isempty(model_inputs.site_elevation)
        inputs.site_elevation_m = model_inputs.site_elevation;
    elseif isfield(model_inputs,'site_elevation_m') && ~isempty(model_inputs.site_elevation_m)
        inputs.site_elevation_m = model_inputs.site_elevation_m;
    else
        % Site-relative default. For core-only runs the datum can be chosen
        % so that the core surface is 0 m and cover is positive above it.
        inputs.site_elevation_m = infer_site_elevation_from_data(data,0);
    end

    % Durations/start time in ka BP
    inputs.start_time_ka = get_rand_value(model_inputs, ...
        {'rand_start_t','rand_start_time','rand_start_time_ka'},n,[]);

    inputs.exposure_duration_ka = get_rand_value(model_inputs, ...
        {'rand_exposure_duration','rand_t_exposed','rand_exposure_t','rand_expo_t'},n,[]);

    inputs.burial_duration_ka = get_rand_value(model_inputs, ...
        {'rand_burial_duration','rand_t_buried','rand_burial_t','rand_bur_t'},n,[]);

    inputs.final_duration_ka = get_rand_value(model_inputs, ...
        {'rand_final_duration','rand_final_state_duration'},n,[]);

end


function [exposed_or_not,cover,diag,fm_options] = build_history_and_cover(inputs,model_interval)

    fm_options = inputs.fm_options;

    if ~isfield(fm_options,'time_dependent_scaling') || isempty(fm_options.time_dependent_scaling)
        fm_options.time_dependent_scaling = false;
    end
    if ~isfield(fm_options,'time_dependent_cover') || isempty(fm_options.time_dependent_cover)
        fm_options.time_dependent_cover = false;
    end
    if ~isfield(fm_options,'time_dependent_erosion') || isempty(fm_options.time_dependent_erosion)
        fm_options.time_dependent_erosion = false;
    end

    diag = initialise_diag(inputs);

    if strcmpi(inputs.cover_mode,'constant')

        % --------------------------------------------------------------
        % Constant cover mode
        % --------------------------------------------------------------
        [t_exposed_yr,t_buried_yr,start_time_yr,duration_truncated] = ...
            derive_one_stage_durations(inputs);

        exposed_or_not = one_stage_logical(t_exposed_yr,t_buried_yr, ...
            inputs.final_state,model_interval);

        % Build cover
        if ~isfield(fm_options,'use_full_intervals') || isempty(fm_options.use_full_intervals)
            fm_options.use_full_intervals = fm_options.time_dependent_scaling || ...
                fm_options.time_dependent_cover || fm_options.time_dependent_erosion;
        end

        if fm_options.use_full_intervals
            cover_logical = exposed_or_not.logical(1:end-1);
        else
            cover_logical = exposed_or_not.reduced_logical;
        end

        [cover_density_burial,cover_type] = get_cover_density(inputs);

        icecover_logical = ~cover_logical;
        cover.z_cm = icecover_logical .* inputs.cover_depth_m .* 100;
        cover.density = ones(size(cover.z_cm)) .* cover_density_burial;

        % Add snow cover during exposed intervals, if applicable. This is
        % treated as constant snow shielding during exposure.
        if ~isempty(inputs.snow_depth)
            icefree_logical = logical(cover_logical);
            cover.z_cm(icefree_logical) = inputs.snow_depth .* 100;
            cover.density(icefree_logical) = inputs.density_snow;
        end

        diag.start_time_yr = start_time_yr;
        diag.start_time_yr_rounded = exposed_or_not.t_total;
        diag.exposure_duration_yr = t_exposed_yr;
        diag.burial_duration_yr = t_buried_yr;
        diag.exposure_duration_yr_rounded = exposed_or_not.t_exposed;
        diag.burial_duration_yr_rounded = exposed_or_not.t_buried;
        diag.duration_truncated = duration_truncated;
        diag.cover_type = cover_type;

    elseif strcmpi(inputs.cover_mode,'linear_thinning')

        % --------------------------------------------------------------
        % Linear-thinning cover mode
        % --------------------------------------------------------------
        if isempty(inputs.start_time_ka) || isnan(inputs.start_time_ka)
            error('rand_start_t is required for cover_mode = linear_thinning.');
        end
        if isnan(inputs.thinning_rate_mka)
            error('rand_thinning_rate is required for cover_mode = linear_thinning.');
        end
        if isnan(inputs.thinning_end_ka)
            error('rand_thinning_end is required for cover_mode = linear_thinning.');
        end

        start_time_yr = inputs.start_time_ka .* 1000;
        thinning_end_yr = inputs.thinning_end_ka .* 1000;

        % If thinning_end is sampled older than the model start time, cap it
        % at the start time.
        duration_truncated = false;
        if thinning_end_yr > start_time_yr
            thinning_end_yr = start_time_yr;
            duration_truncated = true;
        end

        ice_hist = linear_ice_surface_history(start_time_yr, ...
            inputs.thinning_rate_mka, thinning_end_yr, ...
            inputs.initial_ice_surface_m, model_interval, ...
            'final_ice_surface_m',inputs.final_ice_surface_m, ...
            'sample_elevation_m',inputs.site_elevation_m);

        exposed_or_not = ice_hist.exposed_or_not;

        % In linear-thinning mode, the present-day/final state is implied by
        % the final cover depth rather than by model_inputs.final_state.
        if exposed_or_not.logical(end)
            diag.final_state = 'exposed';
        else
            diag.final_state = 'buried';
        end

        % Cover varies through time, so use the interval-resolution cover
        % generated by linear_ice_surface_history and force full resolution.
        fm_options.time_dependent_cover = true;
        fm_options.use_full_intervals = true;

        cover.z_cm = ice_hist.cover_depth_interval_cm;
        cover.density = ones(size(cover.z_cm)) .* inputs.density_ice;

        % Add snow cover during ice-free intervals, if applicable.
        if ~isempty(inputs.snow_depth)
            icefree_logical = cover.z_cm <= 0;
            cover.z_cm(icefree_logical) = inputs.snow_depth .* 100;
            cover.density(icefree_logical) = inputs.density_snow;
        end

        diag.start_time_yr = start_time_yr;
        diag.start_time_yr_rounded = ice_hist.start_time_yr_rounded;
        diag.cover_depth_m = NaN; % no single constant cover depth in this mode
        diag.exposure_duration_yr = exposed_or_not.time_exposed;
        diag.burial_duration_yr = exposed_or_not.time_buried;
        diag.exposure_duration_yr_rounded = exposed_or_not.time_exposed;
        diag.burial_duration_yr_rounded = exposed_or_not.time_buried;
        diag.duration_truncated = duration_truncated;
        diag.thinning_rate_mka = inputs.thinning_rate_mka;
        diag.thinning_end_yr = thinning_end_yr;
        diag.thinning_end_yr_rounded = ice_hist.thinning_end_yr_rounded;
        diag.initial_ice_surface_m = inputs.initial_ice_surface_m;
        diag.final_ice_surface_m = inputs.final_ice_surface_m;
        diag.site_elevation_m = inputs.site_elevation_m;

    else
        error('Unsupported cover_mode. Use constant or linear_thinning.');
    end

    % Common cover diagnostics
    if isempty(cover.z_cm)
        diag.max_cover_depth_m = 0;
        diag.min_cover_depth_m = 0;
    else
        diag.max_cover_depth_m = max(cover.z_cm(:)) ./ 100;
        diag.min_cover_depth_m = min(cover.z_cm(:)) ./ 100;
    end

end


function [t_exposed_yr,t_buried_yr,start_time_yr,duration_truncated] = ...
    derive_one_stage_durations(inputs)

    duration_truncated = false;

    has_exposure = ~isempty(inputs.exposure_duration_ka);
    has_burial = ~isempty(inputs.burial_duration_ka);
    has_start = ~isempty(inputs.start_time_ka);
    has_final = ~isempty(inputs.final_duration_ka);

    if has_exposure && has_burial

        t_exposed_yr = inputs.exposure_duration_ka .* 1000;
        t_buried_yr = inputs.burial_duration_ka .* 1000;
        start_time_yr = t_exposed_yr + t_buried_yr;

    elseif has_start && has_final

        start_time_yr = inputs.start_time_ka .* 1000;
        final_duration_yr = inputs.final_duration_ka .* 1000;

        if final_duration_yr > start_time_yr
            final_duration_yr = start_time_yr;
            duration_truncated = true;
        end

        if strcmpi(inputs.final_state,'exposed')
            t_exposed_yr = final_duration_yr;
            t_buried_yr = start_time_yr - final_duration_yr;
        else
            t_buried_yr = final_duration_yr;
            t_exposed_yr = start_time_yr - final_duration_yr;
        end

    elseif has_start && has_exposure

        start_time_yr = inputs.start_time_ka .* 1000;
        t_exposed_yr = inputs.exposure_duration_ka .* 1000;

        if t_exposed_yr > start_time_yr
            t_exposed_yr = start_time_yr;
            duration_truncated = true;
        end

        t_buried_yr = start_time_yr - t_exposed_yr;

    elseif has_start && has_burial

        start_time_yr = inputs.start_time_ka .* 1000;
        t_buried_yr = inputs.burial_duration_ka .* 1000;

        if t_buried_yr > start_time_yr
            t_buried_yr = start_time_yr;
            duration_truncated = true;
        end

        t_exposed_yr = start_time_yr - t_buried_yr;

    else

        error(['Constant-cover one-stage histories require either ', ...
            'rand_exposure_duration + rand_burial_duration, ', ...
            'or rand_start_t + rand_final_duration, ', ...
            'or rand_start_t plus one duration field.']);

    end

    if t_exposed_yr < 0 || t_buried_yr < 0
        error('Derived exposure/burial duration is negative.');
    end

    if (t_exposed_yr + t_buried_yr) <= 0
        error('Derived one-stage history has zero duration.');
    end

end


function diag = initialise_diag(inputs)

    diag = struct();

    diag.cover_mode = inputs.cover_mode;
    diag.final_state = inputs.final_state;

    diag.start_time_yr = NaN;
    diag.start_time_yr_rounded = NaN;
    diag.exposure_duration_yr = NaN;
    diag.burial_duration_yr = NaN;
    diag.exposure_duration_yr_rounded = NaN;
    diag.burial_duration_yr_rounded = NaN;
    diag.duration_truncated = false;

    diag.cover_depth_m = inputs.cover_depth_m;
    if isempty(inputs.snow_depth)
        diag.snow_depth_m = NaN;
    else
        diag.snow_depth_m = inputs.snow_depth;
    end

    diag.max_cover_depth_m = NaN;
    diag.min_cover_depth_m = NaN;

    diag.thinning_rate_mka = NaN;
    diag.thinning_end_yr = NaN;
    diag.thinning_end_yr_rounded = NaN;
    diag.initial_ice_surface_m = NaN;
    diag.final_ice_surface_m = NaN;
    diag.site_elevation_m = NaN;
    diag.cover_type = '';

end


function [cover_density,cover_type] = get_cover_density(inputs)

    cover_type = lower(strtrim(inputs.cover_type));

    if strcmp(cover_type,'snow')
        cover_density = inputs.density_snow;
    elseif strcmp(cover_type,'rock')
        if isempty(inputs.rock_density)
            error('rock_density is required when cover_type is rock.');
        end
        cover_density = inputs.rock_density;
    elseif strcmp(cover_type,'ice')
        cover_density = inputs.density_ice;
    else
        error('cover_type must be ice, snow, or rock.');
    end

end


function value = get_rand_value(s,field_aliases,n,default_value)

    value = default_value;

    for ii = 1:numel(field_aliases)

        f = field_aliases{ii};

        if isfield(s,f) && ~isempty(s.(f))

            this_value = s.(f);

            if isscalar(this_value)
                value = this_value;
            else
                value = this_value(n);
            end

            return

        end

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


function elev = infer_site_elevation_from_data(data,default_elev)

    elev = default_elev;

    if isempty(data) || ~iscell(data)
        return
    end

    possible_fields = {'site_elevation_m','site_elevation','elevation','elev','position'};

    for ii = 1:numel(possible_fields)

        f = possible_fields{ii};

        if isfield(data{1},f) && ~isempty(data{1}.(f))
            this_elev = data{1}.(f);

            if isnumeric(this_elev)
                elev = this_elev(1);
                return
            end
        end

    end

end
