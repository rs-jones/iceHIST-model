%
% post_plot = plot_icesurface_mcmc_posteriors(MCMC_results)
% post_plot = plot_icesurface_mcmc_posteriors(MCMC_results,save_name,results_dir)
% post_plot = plot_icesurface_mcmc_posteriors(MCMC_results,save_name,results_dir,plot_options)
%
% Posterior diagnostic plots for IceSurface MCMC results.
%
% These plots are different from the generic trace/histogram diagnostics in
% plot_mcmc_diagnostics.m. They translate posterior parameter samples back
% into ice-surface histories and derived ice-history quantities.
%
% SCOPE
%   - MCMC_results.model_family = 'icesurface'
%   - linear_thinning, multistage_piecewise or cyclic_curve histories
%   - core, transect or core_transect data
%
% Figures produced:
%   1. Posterior ice-surface histories through time.
%   2. Posterior distributions of derived IceSurface quantities.
%   3. Posterior exposure duration versus sample elevation/position where
%      sample elevations are available.
%
% The plotted histories are a representative subset of post-burn-in samples
% for speed and readability. Summary histograms/scatters also use a
% representative subset if the chain is very large.
%
% Plot semantics:
%   grey thin lines  = posterior sampled histories;
%   black solid line = posterior median history where an envelope can be calculated;
%   black dashed     = 2.5-97.5% credible interval;
%   blue line/marker = highest-posterior sampled history/sample.
% The blue line is a sampled-history diagnostic, not a unique "bestfit"
% solution and not the posterior median.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function post_plot = plot_icesurface_mcmc_posteriors(MCMC_results,save_name,results_dir,plot_options)

  if nargin < 2
      save_name = '';
  end
  if nargin < 3 || isempty(results_dir)
      results_dir = 'Results';
  end
  if nargin < 4 || isempty(plot_options)
      plot_options = struct();
  end

  if ~isstruct(MCMC_results)
      error('MCMC_results must be a structure.');
  end

  if ~isfield(MCMC_results,'model_family') || ~strcmpi(MCMC_results.model_family,'icesurface')
      error('plot_icesurface_mcmc_posteriors requires IceSurface MCMC results.');
  end

  if ~isfield(MCMC_results,'model_inputs') || ~isfield(MCMC_results,'model_interval')
      error('MCMC_results is missing model_inputs or model_interval.');
  end

  if ~isfield(plot_options,'max_history_lines') || isempty(plot_options.max_history_lines)
      plot_options.max_history_lines = 200;
  end
  if ~isfield(plot_options,'max_metric_samples') || isempty(plot_options.max_metric_samples)
      plot_options.max_metric_samples = 5000;
  end
  if ~isfield(plot_options,'lowstand_threshold_m') || isempty(plot_options.lowstand_threshold_m)
      plot_options.lowstand_threshold_m = get_field_default(MCMC_results.model_inputs,'lowstand_threshold_m',50);
  end
  if ~isfield(plot_options,'exposure_threshold_m') || isempty(plot_options.exposure_threshold_m)
      plot_options.exposure_threshold_m = get_field_default(MCMC_results.model_inputs,'ice_cover_threshold_m',0);
  end

  if ~isempty(save_name) && ~exist(results_dir,'dir')
      [made_dir,msg] = mkdir(results_dir);
      if ~made_dir
          error(['Could not create output directory: ' results_dir '. ' msg]);
      end
  end

  [P,param_names,chain_id,step_id] = flatten_mcmc_params(MCMC_results);

  if isempty(P)
      error('No post-burn-in MCMC samples available to plot.');
  end

  logPost = flatten_logposterior(MCMC_results);

  model_inputs = MCMC_results.model_inputs;
  model_interval = MCMC_results.model_interval;

  n_samples = size(P,1);
  history_idx = representative_indices(n_samples,plot_options.max_history_lines);
  metric_idx = representative_indices(n_samples,plot_options.max_metric_samples);

  history_envelope = summarise_posterior_history_envelope(P(metric_idx,:),param_names,model_inputs,model_interval);

  % Find the highest-posterior sample among finite post-burn-in samples
  finite_logpost = isfinite(logPost);
  if any(finite_logpost)
      finite_idx = find(finite_logpost);
      [~,tmp_best_idx] = max(logPost(finite_idx));
      best_idx = finite_idx(tmp_best_idx);
  else
      [~,best_idx] = max(logPost);
  end

  % Reconstruct selected histories and metrics
  histories = cell(1,numel(history_idx));
  min_ice = NaN(1,numel(metric_idx));
  max_ice = NaN(1,numel(metric_idx));
  time_min_ka = NaN(1,numel(metric_idx));
  lowstand_duration_ka = NaN(1,numel(metric_idx));
  start_time_ka = NaN(1,numel(metric_idx));

  for ii = 1:numel(history_idx)
      params = row_to_params(P(history_idx(ii),:),param_names);
      inputs_i = apply_params_to_icesurface_inputs(model_inputs,params);
      histories{ii} = make_ice_surface_history(inputs_i,1,model_interval);
  end

  for ii = 1:numel(metric_idx)
      params = row_to_params(P(metric_idx(ii),:),param_names);
      inputs_i = apply_params_to_icesurface_inputs(model_inputs,params);
      ice_hist = make_ice_surface_history(inputs_i,1,model_interval);
      [min_ice(ii),max_ice(ii),time_min_ka(ii),lowstand_duration_ka(ii)] = ...
          summarise_ice_history(ice_hist,plot_options.lowstand_threshold_m);
      if isfield(params,'start_time_ka')
          start_time_ka(ii) = params.start_time_ka;
      elseif ~isempty(ice_hist.time)
          start_time_ka(ii) = max(ice_hist.time)./1000;
      end
  end

  best_params = row_to_params(P(best_idx,:),param_names);
  best_inputs = apply_params_to_icesurface_inputs(model_inputs,best_params);
  best_history = make_ice_surface_history(best_inputs,1,model_interval);
  [best_min_ice,best_max_ice,best_time_min_ka,best_lowstand_duration_ka] = ...
      summarise_ice_history(best_history,plot_options.lowstand_threshold_m);

  sample_elevations = infer_relevant_sample_elevations(MCMC_results);
  exposure_summary = [];
  if ~isempty(sample_elevations)
      exposure_summary = summarise_sample_exposure(P(metric_idx,:),param_names,model_inputs,model_interval, ...
          sample_elevations,plot_options.exposure_threshold_m);

      best_cover_history = ice_surface_to_sample_cover(best_history,sample_elevations, ...
          'ice_cover_threshold_m',plot_options.exposure_threshold_m);
      exposure_summary.best_time_exposed_ka = best_cover_history.time_exposed ./ 1000;
      exposure_summary.best_time_buried_ka = best_cover_history.time_buried ./ 1000;
  end

  % -----------------------------------------------------------------------
  % Figure 1: posterior histories
  % -----------------------------------------------------------------------
  fig_hist = figure('Name','IceSurface MCMC posterior histories','Color','w');
  set(fig_hist,'Position',[100 100 950 520]);
  hold on

  h_posterior = gobjects(1,1);
  for ii = 1:numel(histories)
      h = histories{ii};
      if ii == 1
          h_posterior = plot(h.time./1000,h.ice_surface_m,'-', ...
              'Color',[0.75 0.75 0.75], ...
              'DisplayName',['posterior samples (n = ' num2str(numel(histories)) ')']);
      else
          plot(h.time./1000,h.ice_surface_m,'-', ...
              'Color',[0.75 0.75 0.75], ...
              'HandleVisibility','off');
      end
  end

  legend_handles = h_posterior;

  if ~isempty(history_envelope.time_ka)
      h_median_hist = plot(history_envelope.time_ka,history_envelope.median_ice_surface_m,'k-', ...
          'LineWidth',2.4, ...
          'DisplayName','Posterior median');
      h_ci_hist = plot(history_envelope.time_ka,history_envelope.p2p5_ice_surface_m,'k--', ...
          'LineWidth',1.2, ...
          'DisplayName','2.5-97.5% credible interval');
      plot(history_envelope.time_ka,history_envelope.p97p5_ice_surface_m,'k--', ...
          'LineWidth',1.2, ...
          'HandleVisibility','off');
      legend_handles = [legend_handles h_median_hist h_ci_hist];
  end

  h_best = plot(best_history.time./1000,best_history.ice_surface_m,'-', ...
      'Color',[0 0.4470 0.7410], ...
      'LineWidth',2.2, ...
      'DisplayName','Highest-posterior sampled history');

  legend_handles = [legend_handles h_best];

  if ~isempty(sample_elevations)
      y_min = min(sample_elevations(:));
      y_max = max(sample_elevations(:));
      if numel(sample_elevations) == 1
          h_sample = yline(sample_elevations,'k--', ...
              'DisplayName','Sample elevation');
          legend_handles = [legend_handles h_sample];
      else
          h_low = yline(y_min,'k:', ...
              'DisplayName','Lowest sample elevation');
          h_high = yline(y_max,'k--', ...
              'DisplayName','Highest sample elevation');
          legend_handles = [legend_handles h_low h_high];
      end
  end

  xlabel('Time (ka)')
  ylabel('Ice-surface elevation (m)')
  title('Posterior IceSurface histories')
  grid on
  box on

  legend(legend_handles,'Location','best')

  if ~isempty(save_name)
      saveas(fig_hist,fullfile(results_dir,[save_name '_IceSurfacePosteriorHistories.png']));
  end

  % -----------------------------------------------------------------------
  % Figure 2: derived metrics
  % -----------------------------------------------------------------------
  fig_metrics = figure('Name','IceSurface MCMC posterior metrics','Color','w');
  set(fig_metrics,'Position',[120 120 950 720]);
  tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

  nexttile
  histogram(min_ice(~isnan(min_ice)),'FaceAlpha',0.55); hold on
  xline(best_min_ice,'b-','Highest-posterior sample','LineWidth',1.5);
  xlabel('Minimum ice surface (m)')
  ylabel('Posterior samples')
  title('Minimum ice surface')
  grid on

  nexttile
  histogram(time_min_ka(~isnan(time_min_ka)),'FaceAlpha',0.55); hold on
  xline(best_time_min_ka,'b-','Highest-posterior sample','LineWidth',1.5);
  xlabel('Timing of minimum ice surface (ka)')
  ylabel('Posterior samples')
  title('Timing of minimum')
  grid on

  nexttile
  histogram(lowstand_duration_ka(~isnan(lowstand_duration_ka)),'FaceAlpha',0.55); hold on
  xline(best_lowstand_duration_ka,'b-','Highest-posterior sample','LineWidth',1.5);
  xlabel(['Duration below ' num2str(plot_options.lowstand_threshold_m) ' m (kyr)'])
  ylabel('Posterior samples')
  title('Lowstand duration')
  grid on

  nexttile
  scatter(time_min_ka,min_ice,18,[0.55 0.55 0.55],'filled'); hold on
  scatter(best_time_min_ka,best_min_ice,55,'b','filled');
  xlabel('Timing of minimum ice surface (ka)')
  ylabel('Minimum ice surface (m)')
  title('Minimum timing / elevation')
  grid on
  box on

  if ~isempty(save_name)
      saveas(fig_metrics,fullfile(results_dir,[save_name '_IceSurfacePosteriorMetrics.png']));
  end

  % -----------------------------------------------------------------------
  % Figure 3: exposure duration by sample elevation / position
  % -----------------------------------------------------------------------
  fig_exposure = [];
  if ~isempty(exposure_summary)

      fig_exposure = figure('Name','IceSurface MCMC posterior sample exposure','Color','w');
      set(fig_exposure,'Position',[140 140 900 520]);

      if numel(sample_elevations) == 1

          histogram(exposure_summary.time_exposed_ka(:,1),'FaceAlpha',0.55); hold on
          xline(exposure_summary.best_time_exposed_ka(1),'b-','Highest-posterior sample','LineWidth',1.5);
          xlabel('Exposure duration (kyr)')
          ylabel('Posterior samples')
          title('Posterior exposure duration at core/sample elevation')
          grid on

      else

          hold on
          line_idx = representative_indices(size(exposure_summary.time_exposed_ka,1),min(200,size(exposure_summary.time_exposed_ka,1)));

          [sample_elevations_sorted,sort_idx] = sort(sample_elevations(:)');
          exposure_sorted = exposure_summary.time_exposed_ka(:,sort_idx);

          h_samples = gobjects(1,1);
          for ii = 1:numel(line_idx)
              if ii == 1
                  h_samples = plot(sample_elevations_sorted,exposure_sorted(line_idx(ii),:),'-', ...
                      'Color',[0.78 0.78 0.78], ...
                      'DisplayName','posterior samples');
              else
                  plot(sample_elevations_sorted,exposure_sorted(line_idx(ii),:),'-', ...
                      'Color',[0.78 0.78 0.78], ...
                      'HandleVisibility','off');
              end
          end

          q025 = prctile(exposure_sorted,2.5,1);
          q050 = prctile(exposure_sorted,50,1);
          q975 = prctile(exposure_sorted,97.5,1);

          h_median = plot(sample_elevations_sorted,q050,'k-', ...
              'LineWidth',2, ...
              'DisplayName','posterior median');
          h_ci = plot(sample_elevations_sorted,q025,'k--', ...
              'LineWidth',1, ...
              'DisplayName','2.5 / 97.5% interval');
          plot(sample_elevations_sorted,q975,'k--', ...
              'LineWidth',1, ...
              'HandleVisibility','off');

          best_exp_sorted = exposure_summary.best_time_exposed_ka(sort_idx);
          h_best_exp = plot(sample_elevations_sorted,best_exp_sorted,'-', ...
              'Color',[0 0.4470 0.7410], ...
              'LineWidth',2, ...
              'DisplayName','highest-posterior sample');

          xlabel('Sample elevation / position (m)')
          ylabel('Exposure duration (kyr)')
          title('Posterior exposure duration by sample position')
          grid on
          box on
          legend([h_samples h_median h_ci h_best_exp], ...
              {'Posterior samples','Posterior median','2.5 / 97.5% interval','Highest-posterior sample'}, ...
              'Location','best')

      end

      if ~isempty(save_name)
          saveas(fig_exposure,fullfile(results_dir,[save_name '_IceSurfacePosteriorSampleExposure.png']));
      end

  end

  post_plot = struct();
  post_plot.fig_histories = fig_hist;
  post_plot.fig_metrics = fig_metrics;
  post_plot.fig_exposure = fig_exposure;
  post_plot.metric_sample_indices = metric_idx;
  post_plot.history_sample_indices = history_idx;
  post_plot.param_names = param_names;
  post_plot.history_envelope = history_envelope;
  post_plot.min_ice_surface_m = min_ice;
  post_plot.max_ice_surface_m = max_ice;
  post_plot.time_min_ice_surface_ka = time_min_ka;
  post_plot.lowstand_duration_ka = lowstand_duration_ka;
  post_plot.best_params = best_params;
  post_plot.best_min_ice_surface_m = best_min_ice;
  post_plot.best_max_ice_surface_m = best_max_ice;
  post_plot.best_time_min_ice_surface_ka = best_time_min_ka;
  post_plot.best_lowstand_duration_ka = best_lowstand_duration_ka;
  post_plot.sample_elevations_m = sample_elevations;
  post_plot.exposure_summary = exposure_summary;

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%% Local helpers %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function idx = representative_indices(n,max_n)

  if n <= 0
      idx = [];
      return
  end

  max_n = min(max_n,n);

  if n <= max_n
      idx = 1:n;
  else
      idx = unique(round(linspace(1,n,max_n)));
  end

end


function logPost_flat = flatten_logposterior(MCMC_results)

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


function params = row_to_params(row,param_names)

  params = struct();

  for ii = 1:numel(param_names)
      params.(param_names{ii}) = row(ii);
  end

end


function inputs = apply_params_to_icesurface_inputs(model_inputs,params)

  inputs = apply_mcmc_params_to_icesurface_inputs(model_inputs,params);

end


function history_envelope = summarise_posterior_history_envelope(P,param_names,model_inputs,model_interval)

  history_envelope = struct();
  history_envelope.time_ka = [];
  history_envelope.median_ice_surface_m = [];
  history_envelope.p2p5_ice_surface_m = [];
  history_envelope.p97p5_ice_surface_m = [];

  if isempty(P)
      return
  end

  n_samples = size(P,1);
  histories = cell(1,n_samples);
  max_time_ka = 0;

  for ii = 1:n_samples
      params = row_to_params(P(ii,:),param_names);
      inputs_i = apply_params_to_icesurface_inputs(model_inputs,params);
      histories{ii} = make_ice_surface_history(inputs_i,1,model_interval);
      if isfield(histories{ii},'time') && ~isempty(histories{ii}.time)
          max_time_ka = max(max_time_ka,max(histories{ii}.time(:))./1000);
      end
  end

  if max_time_ka <= 0
      return
  end

  grid_step_ka = model_interval ./ 1000;
  if isempty(grid_step_ka) || ~isfinite(grid_step_ka) || grid_step_ka <= 0
      grid_step_ka = max_time_ka ./ 200;
  end

  time_grid_ka = 0:grid_step_ka:max_time_ka;
  if time_grid_ka(end) < max_time_ka
      time_grid_ka = [time_grid_ka max_time_ka];
  end

  ice_matrix = NaN(n_samples,numel(time_grid_ka));

  for ii = 1:n_samples

      h = histories{ii};

      if ~isfield(h,'time') || ~isfield(h,'ice_surface_m') || isempty(h.time) || isempty(h.ice_surface_m)
          continue
      end

      t = h.time(:)' ./ 1000;
      y = h.ice_surface_m(:)';

      [t_unique,unique_idx] = unique(t);
      y_unique = y(unique_idx);

      finite_xy = isfinite(t_unique) & isfinite(y_unique);
      t_unique = t_unique(finite_xy);
      y_unique = y_unique(finite_xy);

      if numel(t_unique) == 1
          [~,nearest_idx] = min(abs(time_grid_ka - t_unique));
          ice_matrix(ii,nearest_idx) = y_unique;
      elseif numel(t_unique) > 1
          ice_matrix(ii,:) = interp1(t_unique,y_unique,time_grid_ka,'linear',NaN);
      end

  end

  history_envelope.time_ka = time_grid_ka;
  history_envelope.median_ice_surface_m = percentile_columns_omitnan(ice_matrix,50);
  history_envelope.p2p5_ice_surface_m = percentile_columns_omitnan(ice_matrix,2.5);
  history_envelope.p97p5_ice_surface_m = percentile_columns_omitnan(ice_matrix,97.5);

end


function q = percentile_columns_omitnan(X,perc)

  q = NaN(1,size(X,2));

  for jj = 1:size(X,2)
      x = X(:,jj);
      x = x(isfinite(x));
      q(jj) = percentile_local(x,perc);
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


function exposure_summary = summarise_sample_exposure(P,param_names,model_inputs,model_interval,sample_elevations,ice_cover_threshold_m)

  n_samples = numel(sample_elevations);
  n_post = size(P,1);

  time_exposed_ka = NaN(n_post,n_samples);
  time_buried_ka = NaN(n_post,n_samples);

  for ii = 1:n_post

      params = row_to_params(P(ii,:),param_names);
      inputs_i = apply_params_to_icesurface_inputs(model_inputs,params);
      ice_hist = make_ice_surface_history(inputs_i,1,model_interval);

      cover_hist = ice_surface_to_sample_cover(ice_hist,sample_elevations, ...
          'ice_cover_threshold_m',ice_cover_threshold_m);

      time_exposed_ka(ii,:) = cover_hist.time_exposed ./ 1000;
      time_buried_ka(ii,:) = cover_hist.time_buried ./ 1000;

  end

  exposure_summary = struct();
  exposure_summary.time_exposed_ka = time_exposed_ka;
  exposure_summary.time_buried_ka = time_buried_ka;

  % Highest posterior sample exposure
  logPost_dummy = [];
  exposure_summary.best_time_exposed_ka = NaN(1,n_samples);

  % The caller fills best exposure separately if required; calculating it
  % here from P(1,:) would be misleading. Use median as fallback.
  exposure_summary.best_time_exposed_ka = prctile(time_exposed_ka,50,1);

end


function val = get_field_default(s,field_name,default_value)

  if isstruct(s) && isfield(s,field_name) && ~isempty(s.(field_name))
      val = s.(field_name);
  else
      val = default_value;
  end

end
