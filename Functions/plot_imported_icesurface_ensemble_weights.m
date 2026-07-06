%
% fig_handles = plot_imported_icesurface_ensemble_weights(ensemble_results,save_name,results_dir)
%
% Plots likelihood-weighted imported IceSurface ensemble results:
%   1. posterior weights by ranked history, plus delta-log-likelihood;
%   2. imported histories, highlighting the highest-weight history.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function fig_handles = plot_imported_icesurface_ensemble_weights(ensemble_results,save_name,results_dir)

  if nargin < 2
      save_name = '';
  end
  if nargin < 3
      results_dir = '';
  end

  fig_handles = struct();

  if ~isfield(ensemble_results,'ranked_table') || isempty(ensemble_results.ranked_table)
      error('ensemble_results.ranked_table is required.');
  end

  ranked = ensemble_results.ranked_table;
  n_ranked = height(ranked);
  rank_x = 1:n_ranked;
  rank_labels = get_rank_labels(ranked);

  % -----------------------------------------------------------------------
  % Posterior weight ranking and relative likelihood
  % -----------------------------------------------------------------------

  fig_handles.weights = figure('Name','Likelihood-weighted imported ice-surface ensemble','Color','w');
  set(fig_handles.weights,'Position',[100 100 950 650]);

  tiledlayout(2,1,'TileSpacing','compact','Padding','compact');

  nexttile
  bar(rank_x,ranked.posterior_weight)
  xlabel('Ranked ice-surface history')
  ylabel('Posterior weight')
  title('Likelihood-weighted imported ice-surface ensemble')
  grid on
  box on
  apply_rank_tick_labels(gca,rank_labels)

  nexttile
  if ismember('logL_all',ranked.Properties.VariableNames) && any(isfinite(ranked.logL_all))
      delta_logL = ranked.logL_all - max(ranked.logL_all(isfinite(ranked.logL_all)));
      plot(rank_x,delta_logL,'o-','LineWidth',1.2)
      ylabel('\Delta log-likelihood from highest-ranked')
  else
      plot(rank_x,ranked.posterior_weight,'o-','LineWidth',1.2)
      ylabel('Posterior weight')
  end
  xlabel('Ranked ice-surface history')
  title('Relative support for non-leading histories')
  grid on
  box on
  apply_rank_tick_labels(gca,rank_labels)

  if ~isempty(save_name)
      save_figure_local(fig_handles.weights,[save_name '_ImportedEnsembleWeights'],results_dir);
  end


  % -----------------------------------------------------------------------
  % Weighted history plot
  % -----------------------------------------------------------------------

  fig_handles.histories = figure('Name','Imported ice-surface histories weighted by likelihood','Color','w');
  hold on

  if isfield(ensemble_results,'history') && ...
          isfield(ensemble_results.history,'common_time_yr') && ...
          ~isempty(ensemble_results.history.common_time_yr) && ...
          isfield(ensemble_results.history,'ice_surface_matrix_m') && ...
          ~isempty(ensemble_results.history.ice_surface_matrix_m)

      time_ka = ensemble_results.history.common_time_yr ./ 1000;
      H = ensemble_results.history.ice_surface_matrix_m;
      weights = ensemble_results.posterior_weight(:);

      h_all = [];
      for ii = 1:size(H,2)
          lw = 0.5 + 3 .* safe_weight(weights,ii);
          h = plot(time_ka,H(:,ii),'Color',[0.7 0.7 0.7],'LineWidth',lw);
          if isempty(h_all)
              h_all = h;
          end
      end

      best_idx = ensemble_results.best_member_index;
      h_best = [];
      if best_idx >= 1 && best_idx <= size(H,2)
          h_best = plot(time_ka,H(:,best_idx),'b-','LineWidth',2.5);
      end

      xlabel('Time (ka)')
      ylabel('Ice-surface elevation (m)')
      title('Imported ice-surface histories weighted by likelihood')
      set_time_axis_zero_left(time_ka)
      grid on
      box on
      if ~isempty(h_all) && ~isempty(h_best)
          legend([h_all h_best],{'Ice-surface histories','Highest-weight history'},'Location','best')
      end

  else

      % Fallback for histories with different time vectors
      h_all = [];
      all_time_ka = [];
      for ii = 1:numel(ensemble_results.history.time_yr)
          if isempty(ensemble_results.history.time_yr{ii})
              continue
          end
          this_time_ka = ensemble_results.history.time_yr{ii} ./ 1000;
          all_time_ka = [all_time_ka; this_time_ka(:)];
          h = plot(this_time_ka, ...
              ensemble_results.history.ice_surface_m{ii}, ...
              'Color',[0.7 0.7 0.7],'LineWidth',0.75);
          if isempty(h_all)
              h_all = h;
          end
      end

      best_idx = ensemble_results.best_member_index;
      h_best = [];
      if best_idx >= 1 && best_idx <= numel(ensemble_results.history.time_yr) && ...
              ~isempty(ensemble_results.history.time_yr{best_idx})
          best_time_ka = ensemble_results.history.time_yr{best_idx} ./ 1000;
          all_time_ka = [all_time_ka; best_time_ka(:)];
          h_best = plot(best_time_ka, ...
              ensemble_results.history.ice_surface_m{best_idx}, ...
              'b-','LineWidth',2.5);
      end

      xlabel('Time (ka)')
      ylabel('Ice-surface elevation (m)')
      title('Imported ice-surface histories weighted by likelihood')
      set_time_axis_zero_left(all_time_ka)
      grid on
      box on
      if ~isempty(h_all) && ~isempty(h_best)
          legend([h_all h_best],{'Ice-surface histories','Highest-weight history'},'Location','best')
      end

  end

  if ~isempty(save_name)
      save_figure_local(fig_handles.histories,[save_name '_ImportedEnsembleHistories'],results_dir);
  end

end


function labels = get_rank_labels(ranked)

  if ismember('member_short_name',ranked.Properties.VariableNames)
      labels = ranked.member_short_name;
  else
      labels = cell(height(ranked),1);
      for ii = 1:height(ranked)
          labels{ii} = sprintf('History_%d',ii);
      end
  end

end


function apply_rank_tick_labels(ax,labels)

  n = numel(labels);
  if n <= 20
      set(ax,'XTick',1:n,'XTickLabel',labels)
      try
          xtickangle(ax,45)
      catch
          axes(ax);
          xtickangle(45)
      end
  end

  % Prevent underscores in names such as History_1 from being rendered as
  % TeX subscripts in Matlab tick labels.
  try
      set(ax,'TickLabelInterpreter','none')
  catch
  end

end


function set_time_axis_zero_left(time_ka)

  % Keep the same time orientation as the MCMC IceSurface posterior plots:
  % present / zero at the left, older time to the right.
  t = time_ka(isfinite(time_ka));

  if ~isempty(t)
      xmin = min(t);
      xmax = max(t);
      if xmin < xmax
          xlim([xmin xmax])
      end
  end

  set(gca,'XDir','normal')

end


function w = safe_weight(weights,idx)

  if isempty(weights) || idx > numel(weights) || ~isfinite(weights(idx))
      w = 0;
  else
      w = weights(idx);
  end

end


function save_figure_local(fig,base_name,results_dir)

  if isempty(results_dir)
      results_dir = pwd;
  end
  if ~exist(results_dir,'dir')
      mkdir(results_dir);
  end

  png_path = fullfile(results_dir,[base_name '.png']);
  fig_path = fullfile(results_dir,[base_name '.fig']);

  try
      saveas(fig,png_path);
      saveas(fig,fig_path);
  catch ME
      warning('Could not save figure %s: %s',base_name,ME.message);
  end

end
