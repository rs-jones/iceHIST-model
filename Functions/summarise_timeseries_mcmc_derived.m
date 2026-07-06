%
% derived = summarise_timeseries_mcmc_derived(MCMC_results)
%
% Calculates TimeSeries-specific derived posterior quantities from retained
% MCMC samples:
%   - absolute threshold value in driver units;
%   - rounded start time actually used by time_series_logical;
%   - exposure duration;
%   - burial duration.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function derived = summarise_timeseries_mcmc_derived(MCMC_results,summary_options)

  if nargin < 2 || isempty(summary_options)
      summary_options = struct();
  end

  if ~isfield(MCMC_results,'model_inputs')
      error('MCMC_results.model_inputs is required.');
  end

  model_inputs = MCMC_results.model_inputs;
  driver = extract_timeseries_driver(model_inputs);

  if isfield(model_inputs,'data_use') && ~isempty(model_inputs.data_use)
      data_use = model_inputs.data_use;
  elseif isfield(driver,'data_use') && ~isempty(driver.data_use)
      data_use = driver.data_use;
  elseif isfield(driver.time_series,'data_use') && ~isempty(driver.time_series.data_use)
      data_use = driver.time_series.data_use;
  else
      data_use = 'normal';
  end

  if isfield(MCMC_results,'model_interval') && ~isempty(MCMC_results.model_interval)
      model_interval = MCMC_results.model_interval;
  else
      model_interval = 1000;
  end

  max_samples = get_option(summary_options,'max_samples', ...
      get_nested_option(MCMC_results,'mcmc_options','derived_summary_max_samples',5000));

  [P,param_names] = flatten_mcmc_params(MCMC_results);

  idx_threshold = find(strcmp(param_names,'threshold_frac'),1);
  idx_start = find(strcmp(param_names,'start_time_ka'),1);
  idx_frac_buried = find(strcmp(param_names,'frac_buried'),1);

  if isempty(idx_threshold) || isempty(idx_start)
      error('TimeSeries derived summaries require threshold_frac and start_time_ka parameters.');
  end

  n_samples_total = size(P,1);
  keep = choose_sample_indices(n_samples_total,max_samples);
  P = P(keep,:);

  n = size(P,1);

  threshold_value = NaN(n,1);
  rounded_start_time_ka = NaN(n,1);
  exposure_duration_ka = NaN(n,1);
  burial_duration_ka = NaN(n,1);

  for ii = 1:n

      threshold_frac = P(ii,idx_threshold);
      start_time_ka = P(ii,idx_start);

      if isempty(idx_frac_buried)
          frac_buried = 0;
      else
          frac_buried = P(ii,idx_frac_buried);
      end

      try
          h = time_series_logical(driver.time_series,threshold_frac,start_time_ka .* 1000, ...
              data_use,model_interval,frac_buried);

          threshold_value(ii) = h.threshold;
          rounded_start_time_ka(ii) = h.t_start_rounded ./ 1000;
          exposure_duration_ka(ii) = h.time_exposed ./ 1000;
          burial_duration_ka(ii) = h.time_buried ./ 1000;
      catch
          % Keep NaN for invalid histories. These should be rare if the MCMC
          % evaluator and prior bounds are configured correctly.
      end

  end

  derived = struct();
  derived.n_samples_total = n_samples_total;
  derived.n_samples_summarised = n;
  derived.sample_indices_used = keep(:);
  derived.data_use = data_use;
  derived.driver_name = get_field_default(driver.time_series,'name','time_series');
  derived.driver_short_name = get_field_default(driver.time_series,'short_name','time_series');
  derived.driver_unit = get_field_default(driver.time_series,'unit','');

  derived.threshold_value = summarise_vector(threshold_value);
  derived.rounded_start_time_ka = summarise_vector(rounded_start_time_ka);
  derived.exposure_duration_ka = summarise_vector(exposure_duration_ka);
  derived.burial_duration_ka = summarise_vector(burial_duration_ka);

  derived.raw.threshold_value = threshold_value;
  derived.raw.rounded_start_time_ka = rounded_start_time_ka;
  derived.raw.exposure_duration_ka = exposure_duration_ka;
  derived.raw.burial_duration_ka = burial_duration_ka;

  finite_exposure = exposure_duration_ka(isfinite(exposure_duration_ka));
  finite_burial = burial_duration_ka(isfinite(burial_duration_ka));

  derived.exposure_duration_nonzero_fraction = fraction_positive(finite_exposure);
  derived.burial_duration_nonzero_fraction = fraction_positive(finite_burial);
  derived.exposure_duration_all_zero = ~isempty(finite_exposure) && all(finite_exposure <= 0);
  derived.burial_duration_all_zero = ~isempty(finite_burial) && all(finite_burial <= 0);

  derived.notes = {};
  if derived.exposure_duration_all_zero
      derived.notes{end+1} = ['All summarised TimeSeries posterior samples have zero exposure duration. ', ...
          'This can be scientifically valid for an always-buried history, but it makes synthetic recovery tests uninformative.'];
  end

  if isfield(MCMC_results,'best') && isfield(MCMC_results.best,'params') && ~isempty(MCMC_results.best.params)
      derived.highest_posterior_sample = summarise_best_history(MCMC_results.best.params,driver,data_use,model_interval);
  end

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%% Local helpers %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function driver = extract_timeseries_driver(model_inputs)

  if isfield(model_inputs,'driver') && isstruct(model_inputs.driver) && isfield(model_inputs.driver,'time_series')
      driver = model_inputs.driver;
  elseif isfield(model_inputs,'time_series') && isstruct(model_inputs.time_series)
      driver = struct();
      driver.time_series = model_inputs.time_series;
  else
      error('TimeSeries MCMC results do not contain a time-series driver.');
  end

end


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


function best = summarise_best_history(params,driver,data_use,model_interval)

  best = struct();

  if ~isfield(params,'threshold_frac') || ~isfield(params,'start_time_ka')
      return
  end

  if isfield(params,'frac_buried')
      frac_buried = params.frac_buried;
  else
      frac_buried = 0;
  end

  h = time_series_logical(driver.time_series,params.threshold_frac,params.start_time_ka .* 1000, ...
      data_use,model_interval,frac_buried);

  best.threshold_frac = params.threshold_frac;
  best.start_time_ka = params.start_time_ka;
  best.frac_buried = frac_buried;
  best.threshold_value = h.threshold;
  best.rounded_start_time_ka = h.t_start_rounded ./ 1000;
  best.exposure_duration_ka = h.time_exposed ./ 1000;
  best.burial_duration_ka = h.time_buried ./ 1000;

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


function value = get_field_default(s,field_name,default_value)

  value = default_value;
  if isstruct(s) && isfield(s,field_name) && ~isempty(s.(field_name))
      value = s.(field_name);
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
