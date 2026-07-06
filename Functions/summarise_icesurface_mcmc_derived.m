%
% derived = summarise_icesurface_mcmc_derived(MCMC_results)
% derived = summarise_icesurface_mcmc_derived(MCMC_results,summary_options)
%
% Calculates scientifically useful derived posterior summaries for
% IceSurface MCMC runs. This is deliberately separate from plotting so that
% reportable quantities are saved inside MCMC_results.summary rather than
% existing only as figure-side diagnostics.
%
% Derived quantities currently include:
%   - minimum and maximum ice-surface elevation;
%   - timing of minimum ice surface;
%   - lowstand duration below a user-defined threshold;
%   - exposure and burial duration by sample elevation/position where
%     sample elevations can be inferred.
%
% The highest-posterior sampled history is reported as a sampled-history
% diagnostic only. It should not be interpreted as a unique "bestfit" model
% or as the posterior median.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function derived = summarise_icesurface_mcmc_derived(MCMC_results,summary_options)

  if nargin < 2 || isempty(summary_options)
      summary_options = struct();
  end

  if ~isstruct(MCMC_results)
      error('MCMC_results must be a structure.');
  end

  if ~isfield(MCMC_results,'model_family') || ~strcmpi(MCMC_results.model_family,'icesurface')
      error('summarise_icesurface_mcmc_derived requires IceSurface MCMC results.');
  end

  model_inputs = MCMC_results.model_inputs;
  model_interval = MCMC_results.model_interval;

  if isfield(MCMC_results,'mcmc_options')
      mcmc_options = MCMC_results.mcmc_options;
  else
      mcmc_options = struct();
  end

  lowstand_threshold_m = get_option(summary_options,'lowstand_threshold_m', ...
      get_field_default(model_inputs,'lowstand_threshold_m',50));

  exposure_threshold_m = get_option(summary_options,'exposure_threshold_m', ...
      get_field_default(model_inputs,'ice_cover_threshold_m',0));

  max_samples = get_option(summary_options,'max_samples', ...
      get_field_default(mcmc_options,'derived_summary_max_samples',5000));

  if isempty(max_samples) || ~isfinite(max_samples) || max_samples <= 0
      max_samples = Inf;
  end

  [P,param_names,chain_id,step_id] = flatten_mcmc_params(MCMC_results);
  logPost = flatten_logposterior_local(MCMC_results);

  if isempty(P)
      error('No post-burn-in MCMC samples available for IceSurface derived summaries.');
  end

  valid_rows = all(isfinite(P),2) & isfinite(logPost);

  P_all = P(valid_rows,:);
  logPost_all = logPost(valid_rows);
  chain_id_all = chain_id(valid_rows);
  step_id_all = step_id(valid_rows);

  n_available = size(P_all,1);

  if n_available == 0
      error('No finite post-burn-in MCMC samples available for IceSurface derived summaries.');
  end

  use_idx = representative_indices(n_available,max_samples);

  P_use = P_all(use_idx,:);
  logPost_use = logPost_all(use_idx);
  chain_id_use = chain_id_all(use_idx);
  step_id_use = step_id_all(use_idx);

  n_use = size(P_use,1);

  min_ice = NaN(n_use,1);
  max_ice = NaN(n_use,1);
  time_min_ka = NaN(n_use,1);
  lowstand_duration_ka = NaN(n_use,1);
  start_time_ka = NaN(n_use,1);

  sample_elevations = infer_relevant_sample_elevations(MCMC_results);
  n_sample_positions = numel(sample_elevations);

  if n_sample_positions > 0
      time_exposed_ka = NaN(n_use,n_sample_positions);
      time_buried_ka = NaN(n_use,n_sample_positions);
  else
      time_exposed_ka = [];
      time_buried_ka = [];
  end

  for ii = 1:n_use

      params = row_to_params(P_use(ii,:),param_names);
      inputs_i = apply_params_to_icesurface_inputs(model_inputs,params);
      ice_hist = make_ice_surface_history(inputs_i,1,model_interval);

      [min_ice(ii),max_ice(ii),time_min_ka(ii),lowstand_duration_ka(ii)] = ...
          summarise_ice_history(ice_hist,lowstand_threshold_m);

      if isfield(params,'start_time_ka')
          start_time_ka(ii) = params.start_time_ka;
      elseif isfield(ice_hist,'time') && ~isempty(ice_hist.time)
          start_time_ka(ii) = max(ice_hist.time(:))./1000;
      end

      if n_sample_positions > 0

          cover_hist = ice_surface_to_sample_cover(ice_hist,sample_elevations, ...
              'ice_cover_threshold_m',exposure_threshold_m);

          time_exposed_ka(ii,:) = cover_hist.time_exposed ./ 1000;
          time_buried_ka(ii,:) = cover_hist.time_buried ./ 1000;

      end

  end

  [~,best_all_idx] = max(logPost_all);

  best_params = row_to_params(P_all(best_all_idx,:),param_names);
  best_inputs = apply_params_to_icesurface_inputs(model_inputs,best_params);
  best_history = make_ice_surface_history(best_inputs,1,model_interval);

  [best_min_ice,best_max_ice,best_time_min_ka,best_lowstand_duration_ka] = ...
      summarise_ice_history(best_history,lowstand_threshold_m);

  if n_sample_positions > 0
      best_cover = ice_surface_to_sample_cover(best_history,sample_elevations, ...
          'ice_cover_threshold_m',exposure_threshold_m);
      best_time_exposed_ka = best_cover.time_exposed ./ 1000;
      best_time_buried_ka = best_cover.time_buried ./ 1000;
  else
      best_time_exposed_ka = [];
      best_time_buried_ka = [];
  end

  derived = struct();

  derived.description = ['Derived IceSurface posterior summaries from post-burn-in MCMC samples. ' ...
      'The highest-posterior sampled history is a sampled-history diagnostic, not a unique bestfit solution.'];

  derived.n_post_burnin_samples_available = n_available;
  derived.n_samples_used = n_use;
  derived.used_representative_subset = n_use < n_available;
  derived.sample_indices_within_finite_postburnin = use_idx;
  derived.chain_id = chain_id_use;
  derived.step_id = step_id_use;

  derived.lowstand_threshold_m = lowstand_threshold_m;
  derived.exposure_threshold_m = exposure_threshold_m;

  derived.minimum_ice_surface_m = summarise_vector(min_ice);
  derived.maximum_ice_surface_m = summarise_vector(max_ice);
  derived.time_of_minimum_ice_surface_ka = summarise_vector(time_min_ka);
  derived.lowstand_duration_ka = summarise_vector(lowstand_duration_ka);
  derived.start_time_ka = summarise_vector(start_time_ka);

  derived.sample_elevations_m = sample_elevations;

  if n_sample_positions > 0
      derived.exposure_duration_by_sample_ka = summarise_matrix_by_column(time_exposed_ka);
      derived.burial_duration_by_sample_ka = summarise_matrix_by_column(time_buried_ka);
  else
      derived.exposure_duration_by_sample_ka = [];
      derived.burial_duration_by_sample_ka = [];
  end

  % Store the subset-level derived values so that users can make their own
  % publication plots without regenerating histories.
  derived.samples.minimum_ice_surface_m = min_ice;
  derived.samples.maximum_ice_surface_m = max_ice;
  derived.samples.time_of_minimum_ice_surface_ka = time_min_ka;
  derived.samples.lowstand_duration_ka = lowstand_duration_ka;
  derived.samples.start_time_ka = start_time_ka;
  derived.samples.logPosterior = logPost_use;
  derived.samples.exposure_duration_by_sample_ka = time_exposed_ka;
  derived.samples.burial_duration_by_sample_ka = time_buried_ka;

  derived.highest_posterior_sample.params = best_params;
  derived.highest_posterior_sample.logPosterior = logPost_all(best_all_idx);
  derived.highest_posterior_sample.chain_id = chain_id_all(best_all_idx);
  derived.highest_posterior_sample.step_id = step_id_all(best_all_idx);
  derived.highest_posterior_sample.minimum_ice_surface_m = best_min_ice;
  derived.highest_posterior_sample.maximum_ice_surface_m = best_max_ice;
  derived.highest_posterior_sample.time_of_minimum_ice_surface_ka = best_time_min_ka;
  derived.highest_posterior_sample.lowstand_duration_ka = best_lowstand_duration_ka;
  derived.highest_posterior_sample.exposure_duration_by_sample_ka = best_time_exposed_ka;
  derived.highest_posterior_sample.burial_duration_by_sample_ka = best_time_buried_ka;

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%% Local helpers %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function logPost_flat = flatten_logposterior_local(MCMC_results)

  logPost = MCMC_results.chain.logPosterior;

  if isfield(MCMC_results,'mcmc_options') && isfield(MCMC_results.mcmc_options,'burnin')
      burnin = MCMC_results.mcmc_options.burnin;
  else
      burnin = 0;
  end

  keep_idx = (burnin+1):size(logPost,1);
  if isempty(keep_idx)
      keep_idx = 1:size(logPost,1);
  end

  logPost_keep = logPost(keep_idx,:);
  logPost_flat = logPost_keep(:);

end


function idx = representative_indices(n,max_n)

  if n <= 0
      idx = [];
      return
  end

  if isinf(max_n)
      max_n = n;
  end

  max_n = min(round(max_n),n);

  if n <= max_n
      idx = (1:n)';
  else
      idx = unique(round(linspace(1,n,max_n)))';
  end

end


function params = row_to_params(row,param_names)

  params = struct();

  for ii = 1:numel(param_names)
      params.(param_names{ii}) = row(ii);
  end

end


function inputs = apply_params_to_icesurface_inputs(model_inputs,params)

  inputs = apply_mcmc_params_to_icesurface_inputs(model_inputs,params);

end


function [min_ice,max_ice,time_min_ka,lowstand_duration_ka] = summarise_ice_history(ice_history,lowstand_threshold_m)

  if isfield(ice_history,'ice_surface_interval_m') && ~isempty(ice_history.ice_surface_interval_m)
      ice = ice_history.ice_surface_interval_m(:)';
      if isfield(ice_history,'time_mid') && ~isempty(ice_history.time_mid)
          time_ref = ice_history.time_mid(:)';
      else
          time_ref = ice_history.time(1:end-1) - ice_history.interval_time(1:end-1)./2;
      end
      interval_time = ice_history.interval_time(1:end-1);
  else
      ice = ice_history.ice_surface_m(:)';
      time_ref = ice_history.time(:)';
      interval_time = [];
  end

  [min_ice,ii] = min(ice);
  max_ice = max(ice);
  time_min_ka = time_ref(ii)./1000;

  if ~isempty(interval_time) && numel(interval_time) == numel(ice)
      lowstand_duration_ka = sum(interval_time(ice <= lowstand_threshold_m))./1000;
  else
      lowstand_duration_ka = NaN;
  end

end


function sample_elevations = infer_relevant_sample_elevations(MCMC_results)

  sample_elevations = [];

  if isfield(MCMC_results,'data_type')
      data_type = lower(char(MCMC_results.data_type));
  else
      data_type = '';
  end

  if contains(data_type,'transect') && isfield(MCMC_results,'transect_data')
      sample_elevations = infer_elevations_from_data(MCMC_results.transect_data,'transect');
      if ~isempty(sample_elevations)
          return
      end
  end

  if isfield(MCMC_results,'model_inputs') && isfield(MCMC_results.model_inputs,'sample_positions_m') && ...
          ~isempty(MCMC_results.model_inputs.sample_positions_m)
      sample_elevations = MCMC_results.model_inputs.sample_positions_m(:)';
      return
  end

  if isfield(MCMC_results,'model_inputs') && isfield(MCMC_results.model_inputs,'site_elevation_m') && ...
          ~isempty(MCMC_results.model_inputs.site_elevation_m)
      sample_elevations = MCMC_results.model_inputs.site_elevation_m;
      return
  end

  if isfield(MCMC_results,'core_data')
      sample_elevations = infer_elevations_from_data(MCMC_results.core_data,'core');
      if ~isempty(sample_elevations)
          sample_elevations = sample_elevations(1);
      end
  end

end


function elevations = infer_elevations_from_data(data,data_kind)

  elevations = [];

  if isempty(data)
      return
  end

  if iscell(data)
      n = numel(data);
      elevations = NaN(1,n);

      for ii = 1:n
          s = data{ii};
          elevations(ii) = get_sample_elevation_value(s,data_kind);
      end

      if all(isnan(elevations))
          elevations = [];
      end

  elseif isstruct(data)

      if isfield(data,'position') && ~isempty(data.position)
          elevations = data.position(:)';
      elseif isfield(data,'elevation') && ~isempty(data.elevation)
          elevations = data.elevation(:)';
      elseif isfield(data,'elev') && ~isempty(data.elev)
          elevations = data.elev(:)';
      elseif isfield(data,'s') && iscell(data.s)
          elevations = infer_elevations_from_data(data.s,data_kind);
      end

  end

end


function val = get_sample_elevation_value(s,data_kind)

  val = NaN;

  if strcmpi(data_kind,'transect')
      preferred_fields = {'position','elevation','elev','sample_elevation_m','site_elevation_m'};
  else
      preferred_fields = {'site_elevation_m','elevation','elev','position','sample_elevation_m'};
  end

  for ii = 1:numel(preferred_fields)
      f = preferred_fields{ii};
      if isfield(s,f) && ~isempty(s.(f)) && isnumeric(s.(f))
          tmp = s.(f);
          val = tmp(1);
          return
      end
  end

end


function s = summarise_vector(x)

  x = x(:);
  x = x(isfinite(x));

  s = struct();
  s.n = numel(x);

  if isempty(x)
      s.mean = NaN;
      s.std = NaN;
      s.p2p5 = NaN;
      s.p16 = NaN;
      s.median = NaN;
      s.p84 = NaN;
      s.p97p5 = NaN;
      return
  end

  s.mean = mean(x);
  s.std = std(x);
  s.p2p5 = percentile_local(x,2.5);
  s.p16 = percentile_local(x,16);
  s.median = percentile_local(x,50);
  s.p84 = percentile_local(x,84);
  s.p97p5 = percentile_local(x,97.5);

end


function s = summarise_matrix_by_column(X)

  n_cols = size(X,2);

  s = struct();
  s.n = NaN(1,n_cols);
  s.mean = NaN(1,n_cols);
  s.std = NaN(1,n_cols);
  s.p2p5 = NaN(1,n_cols);
  s.p16 = NaN(1,n_cols);
  s.median = NaN(1,n_cols);
  s.p84 = NaN(1,n_cols);
  s.p97p5 = NaN(1,n_cols);

  for jj = 1:n_cols
      tmp = summarise_vector(X(:,jj));
      s.n(jj) = tmp.n;
      s.mean(jj) = tmp.mean;
      s.std(jj) = tmp.std;
      s.p2p5(jj) = tmp.p2p5;
      s.p16(jj) = tmp.p16;
      s.median(jj) = tmp.median;
      s.p84(jj) = tmp.p84;
      s.p97p5(jj) = tmp.p97p5;
  end

end


function p = percentile_local(x,perc)

  if isempty(x)
      p = NaN;
      return
  end

  x = sort(x(:));
  n = numel(x);

  if n == 1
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


function val = get_option(options,field_name,default_value)

  if isstruct(options) && isfield(options,field_name) && ~isempty(options.(field_name))
      val = options.(field_name);
  else
      val = default_value;
  end

end


function val = get_field_default(s,field_name,default_value)

  if isstruct(s) && isfield(s,field_name) && ~isempty(s.(field_name))
      val = s.(field_name);
  else
      val = default_value;
  end

end
