%
% transect_out = plot_transect_concs_measWithPred(MC_results)
% transect_out = plot_transect_concs_measWithPred(MC_results,field)
% transect_out = plot_transect_concs_measWithPred(MC_results,field,max_scenarios)
% transect_out = plot_transect_concs_measWithPred(MC_results,field,max_scenarios,transect_axis_mode)
% transect_out = plot_transect_concs_measWithPred(MC_results,field,max_scenarios,transect_axis_mode,save_name,out_dir)
%
% Plots measured surface/transect concentrations with predicted
% concentrations from the model scenarios.
%
% It is intended for MC_results structures containing:
%
%   MC_results.bestfits_transect
%
% and can use a consistency field from either:
%
%   bestfits_transect.*       transect-only consistency
%   bestfits_combined.*       combined core + transect consistency
%
% The plot shows:
%
%   grey lines     = predicted transect profiles for all plotted scenarios
%   green lines    = scenarios satisfying the selected consistency field
%   purple line    = best-fitting scenario, only if no selected scenarios are
%                    consistent
%   coloured marks = measured concentrations with 1-sigma uncertainty
%
% Concentrations are plotted in k atoms g^-1. Axes are linear.
%
% transect_axis_mode controls plot orientation:
%
%   'auto'       = use MC_results.bestfits_transect.transect_type_global
%                  if available; vertical otherwise
%   'vertical'   = x-axis concentration; y-axis transect position/elevation
%                  This is best for elevation transects, where the position
%                  field is height/elevation relative to a common datum.
%   'horizontal' = x-axis transect position/distance; y-axis concentration
%                  This is best for horizontal distance-from-margin transects.
%
% NOTE:
% For horizontal transects, the plotting orientation is supported here, but
% the one-stage model currently needs a separate scientific assumption to
% convert margin-position histories into cover thickness. The current working
% forward-model implementation is the vertical/elevation transect.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function transect_out = plot_transect_concs_measWithPred(MC_results,field,max_scenarios,transect_axis_mode,save_name,out_dir)

  % Check inputs
  if nargin < 1 || nargin > 6
      error('plot_transect_concs_measWithPred has wrong number of inputs!');
  end

  if ~isstruct(MC_results) || ~isfield(MC_results,'bestfits_transect')
      error('MC_results must contain MC_results.bestfits_transect.');
  end

  if nargin < 2 || isempty(field)
      field = default_consistency_field(MC_results);
  end

  % Allow shorthand:
  %   plot_transect_concs_measWithPred(MC_results,'vertical')
  %   plot_transect_concs_measWithPred(MC_results,'horizontal')
  if nargin >= 2 && ~isempty(field)
      if ischar(field) || isstring(field)
          if any(strcmpi(char(string(field)),{'auto','vertical','horizontal'}))
              transect_axis_mode = char(string(field));
              field = default_consistency_field(MC_results);
          end
      end
  end

  if nargin < 3 || isempty(max_scenarios)
      max_scenarios = Inf;
  end

  % Allow:
  %   plot_transect_concs_measWithPred(MC_results,field,'vertical')
  if ischar(max_scenarios) || isstring(max_scenarios)
      transect_axis_mode = char(string(max_scenarios));
      max_scenarios = Inf;
  end

  if nargin < 4 || isempty(transect_axis_mode)
      transect_axis_mode = 'auto';
  end

  if nargin < 5
      save_name = '';
  end

  if nargin < 6
      out_dir = '';
  end

  transect_axis_mode = lower(char(string(transect_axis_mode)));

  bf = MC_results.bestfits_transect;

  if strcmpi(transect_axis_mode,'auto')
      transect_axis_mode = infer_transect_axis_mode(bf);
  end

  if ~(strcmpi(transect_axis_mode,'vertical') || strcmpi(transect_axis_mode,'horizontal'))
      error('transect_axis_mode must be ''auto'', ''vertical'' or ''horizontal''.');
  end

  field = char(string(field));
  consistent = get_field_by_path(MC_results,field);
  consistent = logical(consistent(:))';

  n_scenarios = infer_n_scenarios(bf);

  if numel(consistent) ~= n_scenarios
      error('Consistency field length does not match the number of transect scenarios.');
  end

  % Data are stored in bestfits_transect by onestage_transect.m.
  if isfield(bf,'data')
      data = bf.data;
  elseif isfield(MC_results,'transect_data')
      data = MC_results.transect_data;
  else
      error('Could not find transect data in MC_results.');
  end

  sample_position_m = get_sample_positions_for_plot(bf,data);
  n_samples = numel(data);

  if numel(sample_position_m) ~= n_samples
      error('Number of transect positions does not match number of samples.');
  end

  % Plot all scenarios in grey. For large runs, draw an evenly spaced subset
  % so the figure is reproducible.
  all_scenarios = 1:n_scenarios;
  if isfinite(max_scenarios) && numel(all_scenarios) > max_scenarios
      keep = unique(round(linspace(1,numel(all_scenarios),max_scenarios)));
      all_scenarios = all_scenarios(keep);
  end

  selected = find(consistent);

  % If no scenarios are consistent, overlay the best-fitting scenario in purple
  % so the figure remains useful for diagnostics.
  best_idx = [];
  if isempty(selected)
      best_idx = best_scenario_index(MC_results,field);
      selection_label = [field '\n 0 consistent (purple = best fit)'];
  else
      selection_label = [field '\n ' int2str(numel(selected)) ' consistent'];
  end

  % Nuclide setup and colours
  d_colours = [0.86,0.098,0.106; 0.208,0.475,0.694; 0.291,0.66,0.279; ...
               0.574,0.294,0.615; 0.962,0.479,0; 0.996,0.996,0.199];
  nuclides = [10 14 26];
  pred_fields = {'predN_10','predN_14','predN_26'};
  nuclide_labels = {'^{10}Be','^{14}C','^{26}Al'};
  colour_rows = [2 1 5];

  use_nuclide = false(size(nuclides));

  for k = 1:numel(nuclides)
      if isfield(bf,pred_fields{k})
          pred = bf.(pred_fields{k});
          use_nuclide(k) = any(~isnan(pred(:)));
      end
  end

  if ~any(use_nuclide)
      error('No predicted transect concentration fields were found to plot.');
  end

  n_plots = sum(use_nuclide);
  plot_idx = find(use_nuclide);

  transect_out.fig = figure;
  set(transect_out.fig,'Name','Measured and predicted transect concentrations');
  transect_out.axes = gobjects(1,n_plots);

  left_margin = 0.075;
  right_margin = 0.235;
  bottom_margin = 0.16;
  top_margin = 0.14;
  gap = 0.055;

  ax_height = 1 - bottom_margin - top_margin;
  total_width = 1 - left_margin - right_margin - gap .* max(n_plots-1,0);
  ax_width = total_width ./ n_plots;

  h_all = gobjects(1,n_plots);
  h_sel = gobjects(1,n_plots);
  h_best = gobjects(1,n_plots);
  h_meas = gobjects(1,n_plots);

  p_count = 0;

  for kk = 1:numel(plot_idx)

      k = plot_idx(kk);
      nuclide = nuclides(k);
      pred_field = pred_fields{k};

      p_count = p_count + 1;

      ax_left = left_margin + (p_count-1) .* (ax_width + gap);
      ax = axes('Parent',transect_out.fig,'Position',[ax_left bottom_margin ax_width ax_height]);
      transect_out.axes(p_count) = ax;
      hold(ax,'on');

      pred = bf.(pred_field);
      d_col = d_colours(colour_rows(k),:);

      [N_meas,dN_meas,valid_cols] = get_measured_for_nuclide(data,nuclide);

      % -------------------------------------------------------------------
      % Plot all model scenarios in grey
      % -------------------------------------------------------------------
      for s = 1:numel(all_scenarios)
          scen_idx = all_scenarios(s);
          this_h = plot_prediction_transect(ax,pred,scen_idx,valid_cols,sample_position_m, ...
              [0.75 0.75 0.75],0.6,false,transect_axis_mode);
          if isempty(h_all(p_count)) || ~isgraphics(h_all(p_count))
              h_all(p_count) = this_h;
          end
      end

      % -------------------------------------------------------------------
      % Overlay selected consistent scenarios in green
      % -------------------------------------------------------------------
      for s = 1:numel(selected)
          scen_idx = selected(s);
          this_h = plot_prediction_transect(ax,pred,scen_idx,valid_cols,sample_position_m, ...
              [0.291 0.66 0.279],1.4,true,transect_axis_mode);
          if isempty(h_sel(p_count)) || ~isgraphics(h_sel(p_count))
              h_sel(p_count) = this_h;
          end
      end

      % -------------------------------------------------------------------
      % If no selected scenarios are consistent, overlay the best-fit scenario
      % in purple for diagnostics.
      % -------------------------------------------------------------------
      if isempty(selected) && ~isempty(best_idx)
          h_best(p_count) = plot_prediction_transect(ax,pred,best_idx,valid_cols,sample_position_m, ...
              [0.574,0.294,0.615],1.8,true,transect_axis_mode);
      end

      % -------------------------------------------------------------------
      % Plot measured concentrations and 1-sigma uncertainty.
      % -------------------------------------------------------------------
      for i = 1:numel(N_meas)

          if ~valid_cols(i) || isnan(N_meas(i)) || isnan(sample_position_m(i))
              continue
          end

          N_k = N_meas(i) ./ 1000;
          dN_k = dN_meas(i) ./ 1000;
          if isnan(dN_k)
              dN_k = 0;
          end

          if strcmpi(transect_axis_mode,'vertical')

              % Vertical/elevation transect: concentration on x-axis,
              % position/elevation on y-axis. Uncertainty is horizontal.
              h = plot(ax,[N_k-dN_k N_k+dN_k], ...
                         [sample_position_m(i) sample_position_m(i)], ...
                         '-','Color',d_col,'LineWidth',1.2);
              plot(ax,N_k,sample_position_m(i),'o', ...
                  'MarkerFaceColor',d_col,'MarkerEdgeColor','k','MarkerSize',5);

          else

              % Horizontal/distance transect: position on x-axis,
              % concentration on y-axis. Uncertainty is vertical.
              h = plot(ax,[sample_position_m(i) sample_position_m(i)], ...
                         [N_k-dN_k N_k+dN_k], ...
                         '-','Color',d_col,'LineWidth',1.2);
              plot(ax,sample_position_m(i),N_k,'o', ...
                  'MarkerFaceColor',d_col,'MarkerEdgeColor','k','MarkerSize',5);

          end

          if isempty(h_meas(p_count)) || ~isgraphics(h_meas(p_count))
              h_meas(p_count) = h;
          end
      end

      % -------------------------------------------------------------------
      % Format axes
      % -------------------------------------------------------------------
      if strcmpi(transect_axis_mode,'vertical')
          xlabel(ax,[nuclide_labels{k} sprintf(' concentration \n(k atoms g^{-1})')]);
          if p_count == 1
              ylabel(ax,position_axis_label(transect_axis_mode,MC_results,bf));
          else
              ylabel(ax,'');
          end
      else
          xlabel(ax,position_axis_label(transect_axis_mode,MC_results,bf));
          if p_count == 1
              ylabel(ax,[nuclide_labels{k} sprintf(' concentration \n(k atoms g^{-1})')]);
          else
              ylabel(ax,'');
          end
      end

      title(ax,nuclide_labels{k});
      set(ax,'XScale','linear','YScale','linear');
      grid(ax,'on');
      ax.GridLineStyle = ':';
      box(ax,'on');

      set_axis_limits(ax,pred,all_scenarios,selected,best_idx, ...
          valid_cols,sample_position_m,N_meas,dN_meas,transect_axis_mode);

      transect_out.nuclide(p_count) = nuclide;
      transect_out.sample_position_m{p_count} = sample_position_m;
      transect_out.N_meas{p_count} = N_meas;
      transect_out.dN_meas{p_count} = dN_meas;
      transect_out.valid_cols{p_count} = valid_cols;

  end

  % -----------------------------------------------------------------------
  % One shared legend outside the plotting panels
  % -----------------------------------------------------------------------
  legend_ax = transect_out.axes(1);
  legend_handles = gobjects(0);
  legend_labels = {};

  legend_handles(end+1) = plot(legend_ax,NaN,NaN,'-','Color',[0.75 0.75 0.75], ...
      'LineWidth',0.8); 
  legend_labels{end+1} = 'All scenarios'; 

  if ~isempty(selected)
      legend_handles(end+1) = plot(legend_ax,NaN,NaN,'-o','Color',[0.291 0.66 0.279], ...
          'MarkerFaceColor',[0.291 0.66 0.279], ...
          'MarkerSize',4,'LineWidth',1.4); 
      legend_labels{end+1} = 'Selected consistent'; 
  end

  if isempty(selected) && ~isempty(best_idx)
      legend_handles(end+1) = plot(legend_ax,NaN,NaN,'-o','Color',[0.574,0.294,0.615], ...
          'MarkerFaceColor',[0.574,0.294,0.615], ...
          'MarkerSize',4,'LineWidth',1.8); 
      legend_labels{end+1} = 'Best fit only'; 
  end

  legend_handles(end+1) = plot(legend_ax,NaN,NaN,'o','Color',[0 0 0], ...
      'MarkerFaceColor',[0.5 0.5 0.5], ...
      'MarkerEdgeColor','k','MarkerSize',5); 
  legend_labels{end+1} = 'Measured \pm1\sigma'; 

  transect_out.legend = legend(legend_ax,legend_handles,legend_labels, ...
      'Units','normalized','Box','off');
  set(transect_out.legend,'Position',[0.80 0.43 0.19 0.16]);

  sgtitle_safe(['Predicted transect concentrations: ' sprintf(selection_label)]);

  transect_out.field = field;
  transect_out.all_scenarios = all_scenarios;
  transect_out.selected = selected;
  transect_out.best_idx = best_idx;
  transect_out.consistent = consistent;
  transect_out.selection_label = selection_label;
  transect_out.transect_axis_mode = transect_axis_mode;

  % Optional save
  if ~isempty(save_name)
      if isempty(out_dir)
          out_path = [save_name '_measuredWithPredicted_transect.png'];
      else
          if ~exist(out_dir,'dir')
              mkdir(out_dir);
          end
          out_path = fullfile(out_dir,[save_name '_measuredWithPredicted_transect.png']);
      end
      saveas(transect_out.fig,out_path);
      transect_out.saved_file = out_path;
  end

end


%% Plotting helper functions

function h = plot_prediction_transect(ax,pred,scen_idx,valid_cols,sample_position_m, ...
    plot_col,line_width,use_marker,transect_axis_mode)

  h = gobjects(1);

  if scen_idx < 1 || scen_idx > size(pred,1)
      return
  end

  this_pred = pred(scen_idx,:);
  valid = valid_cols & ~isnan(this_pred) & ~isnan(sample_position_m);

  if ~any(valid)
      return
  end

  pos = sample_position_m(valid);
  N = this_pred(valid) ./ 1000; % atoms/g -> k atoms/g

  [pos_sort,sort_idx] = sort(pos);
  N_sort = N(sort_idx);

  if strcmpi(transect_axis_mode,'vertical')
      x = N_sort;
      y = pos_sort;
  else
      x = pos_sort;
      y = N_sort;
  end

  if use_marker || numel(N_sort) == 1
      h = plot(ax,x,y,'-o','Color',plot_col, ...
          'MarkerFaceColor',plot_col,'MarkerSize',3,'LineWidth',line_width);
  else
      h = plot(ax,x,y,'-','Color',plot_col,'LineWidth',line_width);
  end

end


function set_axis_limits(ax,pred,all_scenarios,selected,best_idx, ...
    valid_cols,sample_position_m,N_meas,dN_meas,transect_axis_mode)

  plot_scenarios = unique([all_scenarios(:); selected(:); best_idx(:)]);

  N_vals = [];
  if ~isempty(plot_scenarios)
      pred_vals = pred(plot_scenarios,valid_cols) ./ 1000;
      N_vals = [N_vals; pred_vals(:)]; 
  end

  meas_low = (N_meas(:) - dN_meas(:)) ./ 1000;
  meas_upp = (N_meas(:) + dN_meas(:)) ./ 1000;
  N_vals = [N_vals; meas_low(:); meas_upp(:)]; 
  N_vals = N_vals(isfinite(N_vals));

  pos_vals = sample_position_m(valid_cols);
  pos_vals = pos_vals(isfinite(pos_vals));

  if isempty(N_vals)
      N_vals = [0 1];
  end
  if isempty(pos_vals)
      pos_vals = [0 1];
  end

  N_min = min([0; N_vals(:)]);
  N_max = max(N_vals(:));
  if N_max <= N_min
      N_max = N_min + 1;
  end

  pos_min = min(pos_vals(:));
  pos_max = max(pos_vals(:));
  if pos_max <= pos_min
      pad = max(1,abs(pos_min).*0.05);
      pos_min = pos_min - pad;
      pos_max = pos_max + pad;
  else
      pad = (pos_max - pos_min) .* 0.05;
      pos_min = pos_min - pad;
      pos_max = pos_max + pad;
  end

  if strcmpi(transect_axis_mode,'vertical')
      xlim(ax,[N_min N_max.*1.05]);
      ylim(ax,[pos_min pos_max]);
  else
      xlim(ax,[pos_min pos_max]);
      ylim(ax,[N_min N_max.*1.05]);
  end

end


%% Data extraction helpers

function [N_meas,dN_meas,valid_cols] = get_measured_for_nuclide(data,nuclide)

  n = numel(data);

  N_meas = NaN(1,n);
  dN_meas = NaN(1,n);
  valid_cols = false(1,n);

  for i = 1:n

      sample = data{i};

      switch nuclide

          case 10
              N_field = 'N10';
              dN_field = 'dN10';
              flag_field = 'nuclide10';

          case 14
              N_field = 'N14';
              dN_field = 'dN14';
              flag_field = 'nuclide14';

          case 26
              N_field = 'N26';
              dN_field = 'dN26';
              flag_field = 'nuclide26';

          otherwise
              error('Unsupported nuclide.');
      end

      has_nuclide = isfield(sample,N_field) && ~isempty(sample.(N_field)) && ...
                    all(~isnan(sample.(N_field)));

      if isfield(sample,flag_field)
          has_nuclide = has_nuclide && sample.(flag_field) == 1;
      end

      if has_nuclide
          N_meas(i) = sample.(N_field);
          if isfield(sample,dN_field) && ~isempty(sample.(dN_field))
              dN_meas(i) = sample.(dN_field);
          else
              dN_meas(i) = NaN;
          end
          valid_cols(i) = true;
      end
  end

end


function sample_position_m = get_sample_positions_for_plot(bf,data)

  if isfield(bf,'sample_position_m') && ~isempty(bf.sample_position_m)
      sample_position_m = bf.sample_position_m(1,:);
      return
  end

  n = numel(data);
  sample_position_m = NaN(1,n);

  for i = 1:n

      sample = data{i};

      if isfield(sample,'position') && ~isempty(sample.position)
          sample_position_m(i) = sample.position;
      elseif isfield(sample,'rel_position') && ~isempty(sample.rel_position)
          sample_position_m(i) = sample.rel_position;
      elseif isfield(sample,'site_elevation_m') && ~isempty(sample.site_elevation_m)
          sample_position_m(i) = sample.site_elevation_m;
      elseif isfield(sample,'elevation') && ~isempty(sample.elevation)
          sample_position_m(i) = sample.elevation;
      elseif isfield(sample,'elev') && ~isempty(sample.elev)
          sample_position_m(i) = sample.elev;
      end
  end

end


function label = position_axis_label(mode,MC_results,bf)

  if nargin < 1 || isempty(mode)
      mode = infer_transect_axis_mode(bf);
  end

  if strcmpi(mode,'horizontal')
      label = 'Transect position / distance (m)';
  else
      label = 'Transect position / elevation (m)';
  end

  if isfield(MC_results,'transect_type')
      if strcmpi(MC_results.transect_type,'horizontal')
          label = 'Distance along transect (m)';
      elseif strcmpi(MC_results.transect_type,'vertical')
          label = 'Elevation / height along transect (m)';
      end
  end

end


%% Model-results helper functions

function n_scenarios = infer_n_scenarios(bf)

  candidates = {'predN_10','predN_14','predN_26'};

  for i = 1:numel(candidates)
      if isfield(bf,candidates{i})
          n_scenarios = size(bf.(candidates{i}),1);
          return
      end
  end

  error('No predN_* fields found in MC_results.bestfits_transect.');

end


function mode = infer_transect_axis_mode(bf)

  mode = 'vertical';

  if isfield(bf,'transect_type_global') && ~isempty(bf.transect_type_global)
      mode = lower(char(string(bf.transect_type_global)));
      return
  end

  if isfield(bf,'transect_type') && ~isempty(bf.transect_type)
      tt = bf.transect_type;
      if iscell(tt)
          mode = lower(char(string(tt{1})));
      else
          mode = lower(char(string(tt(1))));
      end
  end

  if ~(strcmpi(mode,'vertical') || strcmpi(mode,'horizontal'))
      mode = 'vertical';
  end

end


function idx = best_scenario_index(MC_results,field)

  % Use the misfit structure matching the selected consistency field where
  % possible. If a combined consistency field is used, the combined misfit is
  % preferred; otherwise the transect misfit is used.
  if contains(field,'bestfits_combined') && isfield(MC_results,'bestfits_combined')
      bf_metric = MC_results.bestfits_combined;
  else
      bf_metric = MC_results.bestfits_transect;
  end

  if contains(field,'1014') && isfield(bf_metric,'rChi2_1014')
      metric = bf_metric.rChi2_1014;
  elseif contains(field,'1026') && isfield(bf_metric,'rChi2_1026')
      metric = bf_metric.rChi2_1026;
  elseif contains(field,'N10') && isfield(bf_metric,'rChi2_10')
      metric = bf_metric.rChi2_10;
  elseif contains(field,'N14') && isfield(bf_metric,'rChi2_14')
      metric = bf_metric.rChi2_14;
  elseif contains(field,'N26') && isfield(bf_metric,'rChi2_26')
      metric = bf_metric.rChi2_26;
  else
      metric = [];
  end

  if isempty(metric) || all(isnan(metric))
      idx = 1;
      return
  end

  [~,idx] = min(metric);

end


function field = default_consistency_field(MC_results)

  candidates = {};

  if isfield(MC_results,'bestfits_combined')
      candidates = [candidates, { ...
          'bestfits_combined.consistent_1014', ...
          'bestfits_combined.consistent_1026', ...
          'bestfits_combined.consistent_N10', ...
          'bestfits_combined.consistent_N14', ...
          'bestfits_combined.consistent_N26'}];
  end

  candidates = [candidates, { ...
      'bestfits_transect.consistent_1014', ...
      'bestfits_transect.consistent_1026', ...
      'bestfits_transect.consistent_N10', ...
      'bestfits_transect.consistent_N14', ...
      'bestfits_transect.consistent_N26'}];

  first_existing = '';

  for i = 1:numel(candidates)
      if has_field_by_path(MC_results,candidates{i})
          vals = get_field_by_path(MC_results,candidates{i});
          if isempty(first_existing)
              first_existing = candidates{i};
          end
          if any(logical(vals(:)))
              field = candidates{i};
              return
          end
      end
  end

  if ~isempty(first_existing)
      field = first_existing;
  else
      error('Could not find a transect consistency field to plot.');
  end

end


function tf = has_field_by_path(s,path_str)

  parts = split(char(string(path_str)),'.');
  tf = true;
  x = s;

  for i = 1:numel(parts)
      p = parts{i};
      if isstruct(x) && isfield(x,p)
          x = x.(p);
      else
          tf = false;
          return
      end
  end

end


function val = get_field_by_path(s,path_str)

  parts = split(char(string(path_str)),'.');
  val = s;

  for i = 1:numel(parts)
      p = parts{i};
      if isstruct(val) && isfield(val,p)
          val = val.(p);
      else
          error(['Could not find field path: ' char(string(path_str))]);
      end
  end

end


function sgtitle_safe(txt)

  if exist('sgtitle','file') == 2
      sgtitle(txt,'Interpreter','none');
  else
      annotation('textbox',[0 0.94 1 0.05], ...
          'String',txt,'EdgeColor','none','HorizontalAlignment','center', ...
          'Interpreter','none');
  end

end
