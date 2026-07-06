%
% derived = summarise_periods_mcmc_derived(MCMC_results)
%
% Calculates DynamicPeriods-specific derived posterior quantities from
% retained MCMC samples:
%   - rounded model start time;
%   - total exposure duration;
%   - total burial duration;
%   - number of exposure periods represented in the reduced history.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function derived = summarise_periods_mcmc_derived(MCMC_results,summary_options)

  if nargin < 2 || isempty(summary_options)
      summary_options = struct();
  end

  if ~isfield(MCMC_results,'model_inputs')
      error('MCMC_results.model_inputs is required.');
  end

  model_inputs = MCMC_results.model_inputs;

  if ~isfield(model_inputs,'expo_mids') || isempty(model_inputs.expo_mids)
      error('DynamicPeriods derived summaries require model_inputs.expo_mids.');
  end

  if isfield(model_inputs,'mids_type') && ~isempty(model_inputs.mids_type)
      mids_type = model_inputs.mids_type;
  else
      mids_type = 'exposure';
  end

  if isfield(model_inputs,'recent_exp') && ~isempty(model_inputs.recent_exp)
      recent_exp = model_inputs.recent_exp;
  else
      recent_exp = [];
  end

  if isfield(MCMC_results,'model_interval') && ~isempty(MCMC_results.model_interval)
      model_interval = MCMC_results.model_interval;
  else
      model_interval = 1000;
  end

  max_samples = get_option(summary_options,'max_samples', ...
      get_nested_option(MCMC_results,'mcmc_options','derived_summary_max_samples',5000));

  [P,param_names] = flatten_mcmc_params(MCMC_results);

  idx_start = find(strcmp(param_names,'start_time_ka'),1);
  idx_duration = find(strcmp(param_names,'period_duration_ka'),1);
  idx_startexpo = find(strcmp(param_names,'initial_exposure_duration_ka'),1);
  idx_burial_fraction = find(strcmp(param_names,'burial_fraction'),1);

  data_type = 'unknown';
  if isfield(MCMC_results,'data_type') && ~isempty(MCMC_results.data_type)
      data_type = lower(char(MCMC_results.data_type));
  end

  if isempty(idx_start) || isempty(idx_duration)
      error('DynamicPeriods derived summaries require start_time_ka and period_duration_ka parameters.');
  end

  n_samples_total = size(P,1);
  keep = choose_sample_indices(n_samples_total,max_samples);
  P = P(keep,:);

  n = size(P,1);

  rounded_start_time_ka = NaN(n,1);
  exposure_duration_ka = NaN(n,1);
  burial_duration_ka = NaN(n,1);
  n_exposure_periods = NaN(n,1);
  n_burial_periods = NaN(n,1);

  do_transect_burial_summary = any(strcmp(data_type,{'transect','core_transect'})) && ~isempty(idx_burial_fraction) && ...
      isfield(MCMC_results,'transect_data') && ~isempty(MCMC_results.transect_data);

  if do_transect_burial_summary
      sample_positions = get_sample_positions_from_data(MCMC_results.transect_data);
      pos_scaled = rescale_positions(sample_positions);
      sample_mean_exposure_duration_ka = NaN(n,1);
      sample_min_exposure_duration_ka = NaN(n,1);
      sample_max_exposure_duration_ka = NaN(n,1);
      sample_mean_burial_duration_ka = NaN(n,1);
      sample_min_burial_duration_ka = NaN(n,1);
      sample_max_burial_duration_ka = NaN(n,1);
  else
      sample_positions = [];
      pos_scaled = [];
      sample_mean_exposure_duration_ka = [];
      sample_min_exposure_duration_ka = [];
      sample_max_exposure_duration_ka = [];
      sample_mean_burial_duration_ka = [];
      sample_min_burial_duration_ka = [];
      sample_max_burial_duration_ka = [];
  end

  for ii = 1:n

      start_time_ka = P(ii,idx_start);
      period_duration_ka = P(ii,idx_duration);

      if isempty(idx_startexpo)
          initial_exposure_duration_ka = [];
      else
          initial_exposure_duration_ka = P(ii,idx_startexpo);
      end

      try
          h = var_periods_logical(start_time_ka,model_inputs.expo_mids,period_duration_ka, ...
              mids_type,initial_exposure_duration_ka,recent_exp,model_interval);

          rounded_start_time_ka(ii) = h.time(1) ./ 1000;
          exposure_duration_ka(ii) = h.time_exposed ./ 1000;
          burial_duration_ka(ii) = h.time_buried ./ 1000;

          red_log = logical(h.reduced_logical);
          if ~isempty(red_log)
              red_log = red_log(1:end-1); % final present-day zero-duration node
          end
          n_exposure_periods(ii) = sum(red_log);
          n_burial_periods(ii) = sum(~red_log);

          if do_transect_burial_summary
              burial_fraction = max(0,min(1,P(ii,idx_burial_fraction)));
              exp_s = NaN(1,numel(pos_scaled));
              bur_s = NaN(1,numel(pos_scaled));

              for ss = 1:numel(pos_scaled)
                  h_s = var_periods_logical(start_time_ka,model_inputs.expo_mids,period_duration_ka, ...
                      mids_type,initial_exposure_duration_ka,recent_exp,model_interval,burial_fraction .* pos_scaled(ss));
                  exp_s(ss) = h_s.time_exposed ./ 1000;
                  bur_s(ss) = h_s.time_buried ./ 1000;
              end

              sample_mean_exposure_duration_ka(ii) = mean(exp_s,'omitnan');
              sample_min_exposure_duration_ka(ii) = min_finite(exp_s);
              sample_max_exposure_duration_ka(ii) = max_finite(exp_s);
              sample_mean_burial_duration_ka(ii) = mean(bur_s,'omitnan');
              sample_min_burial_duration_ka(ii) = min_finite(bur_s);
              sample_max_burial_duration_ka(ii) = max_finite(bur_s);
          end

      catch
          % Keep NaN for invalid histories. These should be rare if the MCMC
          % evaluator and prior bounds are configured correctly.
      end

  end

  derived = struct();
  derived.available = true;
  derived.error = '';
  derived.n_samples_total = n_samples_total;
  derived.n_samples_summarised = n;
  derived.sample_indices_used = keep(:);
  derived.mids_type = mids_type;
  derived.expo_mids_ka = model_inputs.expo_mids;

  derived.rounded_start_time_ka = summarise_vector(rounded_start_time_ka);
  derived.exposure_duration_ka = summarise_vector(exposure_duration_ka);
  derived.burial_duration_ka = summarise_vector(burial_duration_ka);
  derived.n_exposure_periods = summarise_vector(n_exposure_periods);
  derived.n_burial_periods = summarise_vector(n_burial_periods);

  derived.raw.rounded_start_time_ka = rounded_start_time_ka;
  derived.raw.exposure_duration_ka = exposure_duration_ka;
  derived.raw.burial_duration_ka = burial_duration_ka;
  derived.raw.n_exposure_periods = n_exposure_periods;
  derived.raw.n_burial_periods = n_burial_periods;

  if do_transect_burial_summary
      derived.transect_position_scaled_burial_fraction = true;
      derived.transect_sample_positions_m = sample_positions;
      derived.transect_sample_position_scale = pos_scaled;
      derived.sample_mean_exposure_duration_ka = summarise_vector(sample_mean_exposure_duration_ka);
      derived.sample_min_exposure_duration_ka = summarise_vector(sample_min_exposure_duration_ka);
      derived.sample_max_exposure_duration_ka = summarise_vector(sample_max_exposure_duration_ka);
      derived.sample_mean_burial_duration_ka = summarise_vector(sample_mean_burial_duration_ka);
      derived.sample_min_burial_duration_ka = summarise_vector(sample_min_burial_duration_ka);
      derived.sample_max_burial_duration_ka = summarise_vector(sample_max_burial_duration_ka);
      derived.raw.sample_mean_exposure_duration_ka = sample_mean_exposure_duration_ka;
      derived.raw.sample_min_exposure_duration_ka = sample_min_exposure_duration_ka;
      derived.raw.sample_max_exposure_duration_ka = sample_max_exposure_duration_ka;
      derived.raw.sample_mean_burial_duration_ka = sample_mean_burial_duration_ka;
      derived.raw.sample_min_burial_duration_ka = sample_min_burial_duration_ka;
      derived.raw.sample_max_burial_duration_ka = sample_max_burial_duration_ka;
  else
      derived.transect_position_scaled_burial_fraction = false;
  end

  finite_exposure = exposure_duration_ka(isfinite(exposure_duration_ka));
  finite_burial = burial_duration_ka(isfinite(burial_duration_ka));

  derived.exposure_duration_nonzero_fraction = fraction_positive(finite_exposure);
  derived.burial_duration_nonzero_fraction = fraction_positive(finite_burial);
  derived.exposure_duration_all_zero = ~isempty(finite_exposure) && all(finite_exposure <= 0);
  derived.burial_duration_all_zero = ~isempty(finite_burial) && all(finite_burial <= 0);

  derived.notes = {};
  if derived.exposure_duration_all_zero
      derived.notes{end+1} = ['All summarised DynamicPeriods posterior samples have zero exposure duration. ', ...
          'This can be scientifically valid for an always-buried history, but it makes synthetic recovery tests uninformative.'];
  end

  if do_transect_burial_summary
      derived.notes{end+1} = ['For DynamicPeriods transect/core+transect results with burial_fraction, exposure_duration_ka and burial_duration_ka ', ...
          'summarise the nominal shared period history. Sample-level position-scaled summaries are available in the sample_* fields.'];
  elseif strcmp(data_type,'transect')
      derived.notes{end+1} = 'DynamicPeriods transect derived summaries describe the shared period history applied to all transect samples.';
  elseif strcmp(data_type,'core_transect')
      derived.notes{end+1} = 'DynamicPeriods core+transect derived summaries describe the shared period history applied to both datasets.';
  end

  if isfield(MCMC_results,'best') && isfield(MCMC_results.best,'params') && ~isempty(MCMC_results.best.params)
      try
          derived.highest_posterior_sample = summarise_best_history(MCMC_results.best.params,model_inputs,mids_type,recent_exp,model_interval);
      catch ME
          % The highest-posterior sampled-history diagnostic should not be
          % allowed to invalidate the main posterior-duration summaries.
          derived.highest_posterior_sample = [];
          derived.highest_posterior_sample_error = ME.message;
          derived.notes{end+1} = ['Could not summarise highest-posterior sampled DynamicPeriods history: ' ME.message];
      end
  end

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%% Local helpers %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function idx = choose_sample_indices(n,max_samples)

  if isempty(max_samples) || isinf(max_samples) || max_samples >= n
      idx = 1:n;
      return
  end

  max_samples = max(1,round(max_samples));
  idx = unique(round(linspace(1,n,max_samples)));

end


function out = summarise_vector(x)

  x = x(:);
  x = x(isfinite(x));

  out = struct();
  out.n = numel(x);

  if isempty(x)
      out.mean = NaN;
      out.std = NaN;
      out.p2p5 = NaN;
      out.p16 = NaN;
      out.median = NaN;
      out.p84 = NaN;
      out.p97p5 = NaN;
      return
  end

  out.mean = mean(x);
  out.std = std(x);
  out.p2p5 = percentile_local(x,2.5);
  out.p16 = percentile_local(x,16);
  out.median = percentile_local(x,50);
  out.p84 = percentile_local(x,84);
  out.p97p5 = percentile_local(x,97.5);

end


function best = summarise_best_history(params,model_inputs,mids_type,recent_exp,model_interval)

  best = struct();

  if ~isfield(params,'start_time_ka') || ~isfield(params,'period_duration_ka')
      return
  end

  if isfield(params,'initial_exposure_duration_ka')
      initial_exposure_duration_ka = params.initial_exposure_duration_ka;
  else
      initial_exposure_duration_ka = [];
  end

  h = var_periods_logical(params.start_time_ka,model_inputs.expo_mids,params.period_duration_ka, ...
      mids_type,initial_exposure_duration_ka,recent_exp,model_interval);

  best.start_time_ka = params.start_time_ka;
  best.period_duration_ka = params.period_duration_ka;
  best.initial_exposure_duration_ka = initial_exposure_duration_ka;
  if isfield(params,'burial_fraction')
      best.burial_fraction = params.burial_fraction;
  end
  best.rounded_start_time_ka = h.time(1) ./ 1000;
  best.exposure_duration_ka = h.time_exposed ./ 1000;
  best.burial_duration_ka = h.time_buried ./ 1000;
  red_log = logical(h.reduced_logical);
  if ~isempty(red_log)
      red_log = red_log(1:end-1);
  end
  best.n_exposure_periods = sum(red_log);
  best.n_burial_periods = sum(~red_log);

end


function f = fraction_positive(x)

  x = x(:);
  x = x(isfinite(x));

  if isempty(x)
      f = NaN;
  else
      f = sum(x > 0) ./ numel(x);
  end

end


function y = min_finite(x)

  x = x(isfinite(x));
  if isempty(x)
      y = NaN;
  else
      y = min(x);
  end

end


function y = max_finite(x)

  x = x(isfinite(x));
  if isempty(x)
      y = NaN;
  else
      y = max(x);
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


function p = percentile_local(x,perc)

  x = sort(x(:));
  n = numel(x);

  if n == 0
      p = NaN;
      return
  elseif n == 1
      p = x;
      return
  end

  pos = 1 + (perc/100) .* (n-1);
  lo = floor(pos);
  hi = ceil(pos);

  if lo == hi
      p = x(lo);
  else
      w = pos - lo;
      p = (1-w).*x(lo) + w.*x(hi);
  end

end


function value = get_nested_option(s,outer,inner,default_value)

  value = default_value;
  if isstruct(s) && isfield(s,outer) && isstruct(s.(outer)) && ...
          isfield(s.(outer),inner) && ~isempty(s.(outer).(inner))
      value = s.(outer).(inner);
  end

end


function value = get_option(s,field_name,default_value)

  value = default_value;
  if isstruct(s) && isfield(s,field_name) && ~isempty(s.(field_name))
      value = s.(field_name);
  end

end
