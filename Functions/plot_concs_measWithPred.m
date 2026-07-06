%
% conc_out = plot_concs_measWithPred(MC_results)
% conc_out = plot_concs_measWithPred(MC_results,field)
% conc_out = plot_concs_measWithPred(MC_results,field,max_scenarios)
% conc_out = plot_concs_measWithPred(MC_results,field,max_scenarios,y_axis_mode)
% conc_out = plot_concs_measWithPred(MC_results,field,max_scenarios,y_axis_mode,save_name,out_dir)
%
% Plots measured core concentrations with predicted concentrations from the
% model scenarios.
%
% This version is intended for the time-series and periods core models that
% use MC_results.bestfits_core.predN_10 / predN_14 / predN_26.
%
% The plot shows:
%
%   grey lines  = predicted profiles for all plotted Monte Carlo scenarios
%   green lines = scenarios satisfying the selected consistency field
%   purple line = best-fitting scenario, only if no selected scenarios are
%                 consistent
%   coloured boxes = measured concentrations and 1-sigma uncertainty ranges
%
% Concentrations are plotted in k atoms g^-1, matching plot_core_concs.m.
% The x-axis is linear.
%
% y_axis_mode controls the depth axes:
%
%   'independent' = each nuclide panel uses its own deepest measured sample
%   'same'        = all panels use the deepest measured sample of any
%                   plotted nuclide
%
% IMPORTANT:
% The forward model output currently contains predicted concentrations only
% for the measured sample intervals / measurement groups. Therefore, the
% predicted "profiles" plotted here connect representative sample depths
% for those measured/modelled intervals. They are not continuous
% concentration profiles calculated on a fine synthetic depth grid.
%
% For combined measurements, the representative plotting depth is the
% mineral-weighted midpoint of the physical pieces used for that nuclide.
% This uses the same nuclide-specific geometry as the measured boxes.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function conc_out = plot_concs_measWithPred(MC_results,field,max_scenarios,y_axis_mode,save_name,out_dir)

  % Check inputs
  if nargin < 1 || nargin > 6
      error('plot_concs_measWithPred has wrong number of inputs!');
  end

  if ~isstruct(MC_results) || ~isfield(MC_results,'bestfits_core')
      error('MC_results must be a structure returned by run_timeseries.m or run_periods.m.');
  end

  % Allow a shorthand call:
  %   plot_concs_measWithPred(MC_results,'same')
  %   plot_concs_measWithPred(MC_results,'independent')
  if nargin >= 2 && ~isempty(field)
      if ischar(field) || isstring(field)
          if any(strcmpi(char(string(field)),{'same','shared','common','independent'}))
              y_axis_mode = char(string(field));
              field = [];
          end
      end
  end

  if nargin < 2 || isempty(field)
      field = default_consistency_field(MC_results);
  end

  % By default, plot every scenario. For very large Monte Carlo runs this can
  % be slow, so max_scenarios can be used to draw a reproducible subset.
  if nargin < 3 || isempty(max_scenarios)
      max_scenarios = Inf;
  end

  % Allow:
  %   plot_concs_measWithPred(MC_results,field,'same')
  if ischar(max_scenarios) || isstring(max_scenarios)
      y_axis_mode = char(string(max_scenarios));
      max_scenarios = Inf;
  end

  if nargin < 4 || isempty(y_axis_mode)
      y_axis_mode = 'independent';
  end
  y_axis_mode = lower(char(string(y_axis_mode)));
  if strcmpi(y_axis_mode,'shared') || strcmpi(y_axis_mode,'common')
      y_axis_mode = 'same';
  end
  if ~(strcmpi(y_axis_mode,'independent') || strcmpi(y_axis_mode,'same'))
      error('y_axis_mode must be ''independent'' or ''same''.');
  end

  if nargin < 5
      save_name = '';
  end

  if nargin < 6
      out_dir = '';
  end

  field = char(string(field));

  bf = MC_results.bestfits_core;

  if isfield(bf,'data')
      data = bf.data;
  elseif isfield(MC_results,'core_data')
      data = MC_results.core_data;
  else
      error('Could not find core data in MC_results.');
  end

  consistent = get_field_by_path(MC_results,field);
  consistent = logical(consistent(:))';

  % Determine how many model scenarios are available
  n_scenarios = infer_n_scenarios(bf);

  if numel(consistent) ~= n_scenarios
      error('Consistency field length does not match the number of model scenarios.');
  end

  % Plot all scenarios in grey by default. For large runs, draw an evenly
  % spaced subset rather than a random subset, so the figure is reproducible.
  all_scenarios = 1:n_scenarios;
  if isfinite(max_scenarios) && numel(all_scenarios) > max_scenarios
      keep = unique(round(linspace(1,numel(all_scenarios),max_scenarios)));
      all_scenarios = all_scenarios(keep);
  end

  selected = find(consistent);

  % If none are consistent, overlay the best-fitting scenario in purple so the
  % figure remains useful for diagnostics.
  best_idx = [];
  if isempty(selected)
      best_idx = best_scenario_index(MC_results,field);
      selection_label = [field '\n 0 consistent (purple = best fit)'];
  else
      selection_label = [field '\n ' int2str(numel(selected)) ' consistent'];
  end

  % Nuclide setup and colours
  d_colours = [0.86,0.098,0.106; 0.208,0.475,0.694; 0.291,0.66,0.279; ...
               0.574,0.294,0.615; 0.962,0.479,0; 0.996,0.996,0.199]; % Dark
  l_colours = [0.98,0.703,0.68; 0.699,0.801,0.887; 0.797,0.918,0.77; ...
               0.867,0.793,0.891; 0.992,0.848,0.648; 0.996,0.996,0.598]; % Light

  nuclides = [10 14 26];
  pred_fields = {'predN_10','predN_14','predN_26'};
  nuclide_labels = {'^{10}Be','^{14}C','^{26}Al'};
  colour_rows = [2 1 5]; % 10Be blue, 14C red, 26Al orange

  use_nuclide = false(size(nuclides));

  for k = 1:numel(nuclides)
      if isfield(bf,pred_fields{k})
          pred = bf.(pred_fields{k});
          use_nuclide(k) = any(~isnan(pred(:)));
      end
  end

  if ~any(use_nuclide)
      error('No predicted concentration fields were found to plot.');
  end

  n_plots = sum(use_nuclide);
  plot_idx = find(use_nuclide);

  conc_out.fig = figure;
  set(conc_out.fig,'Name','Measured and predicted core concentrations');
  conc_out.axes = gobjects(1,n_plots);

  % -----------------------------------------------------------------------
  % Use manual subplot positions so the panels remain equal size and a
  % single shared legend can sit outside the plotting area.
  % -----------------------------------------------------------------------
  left_margin = 0.075;
  right_margin = 0.235; % space for legend
  bottom_margin = 0.16;
  top_margin = 0.14;
  gap = 0.055;

  ax_height = 1 - bottom_margin - top_margin;
  total_width = 1 - left_margin - right_margin - gap .* max(n_plots-1,0);
  ax_width = total_width ./ n_plots;

  % Store handles for legend construction
  h_all = gobjects(1,n_plots);
  h_sel = gobjects(1,n_plots);
  h_best = gobjects(1,n_plots);
  h_meas = gobjects(1,n_plots);

  y_lims = NaN(n_plots,2);

  p_count = 0;

  for kk = 1:numel(plot_idx)

      k = plot_idx(kk);
      nuclide = nuclides(k);
      pred_field = pred_fields{k};

      p_count = p_count + 1;

      ax_left = left_margin + (p_count-1) .* (ax_width + gap);
      ax = axes('Parent',conc_out.fig,'Position',[ax_left bottom_margin ax_width ax_height]);
      conc_out.axes(p_count) = ax;
      hold(ax,'on');

      pred = bf.(pred_field);
      c_row = colour_rows(k);
      d_col = d_colours(c_row,:);
      l_col = l_colours(c_row,:);

      % Get measured concentration/depth information for this nuclide.
      % profile_depth is the representative plotting depth used by the
      % predicted profile lines. It is calculated from the same
      % nuclide-specific geometry used for the measurement boxes.
      [N_meas,dN_meas,valid_cols,profile_depth,depth_top,depth_bottom,weights] = ...
          get_measured_for_nuclide(data,nuclide);

      % -------------------------------------------------------------------
      % Plot all model scenarios in grey
      % -------------------------------------------------------------------
      for s = 1:numel(all_scenarios)
          scen_idx = all_scenarios(s);
          this_h = plot_prediction_profile(ax,pred,scen_idx,valid_cols,profile_depth, ...
              [0.75 0.75 0.75],0.6,false);
          if isempty(h_all(p_count)) || ~isgraphics(h_all(p_count))
              h_all(p_count) = this_h;
          end
      end

      % -------------------------------------------------------------------
      % Overlay selected consistent scenarios in green. Small markers show
      % the exact representative sample depths used by the profile line.
      % -------------------------------------------------------------------
      for s = 1:numel(selected)
          scen_idx = selected(s);
          this_h = plot_prediction_profile(ax,pred,scen_idx,valid_cols,profile_depth, ...
              [0.291 0.66 0.279],1.4,true);
          if isempty(h_sel(p_count)) || ~isgraphics(h_sel(p_count))
              h_sel(p_count) = this_h;
          end
      end

      % -------------------------------------------------------------------
      % If no selected scenarios are consistent, overlay the best-fit
      % scenario in purple for diagnostics.
      % -------------------------------------------------------------------
      if isempty(selected) && ~isempty(best_idx)
          h_best(p_count) = plot_prediction_profile(ax,pred,best_idx,valid_cols,profile_depth, ...
              [0.574,0.294,0.615],1.8,true);
      end

      % -------------------------------------------------------------------
      % Plot measured concentrations on top, using the same box style as
      % plot_core_concs.m. Concentrations are converted to k atoms g^-1.
      % -------------------------------------------------------------------
      for i = 1:numel(N_meas)

          if ~valid_cols(i) || isnan(N_meas(i))
              continue
          end

          % Plot mean concentration as a pale vertical line spanning the
          % full depth range of the piece(s) included in this measurement.
          xx_mean = [N_meas(i) N_meas(i)] ./ 1000;
          yy_mean = [max(depth_bottom{i}) min(depth_top{i})];
          plot(ax,xx_mean,yy_mean,'Color',l_col,'LineWidth',1.0);

          % Plot 1-sigma concentration uncertainty box for each physical
          % piece represented by the measurement.
          N_low = N_meas(i) - dN_meas(i);
          N_upp = N_meas(i) + dN_meas(i);
          xx_box = [N_low N_low N_upp N_upp N_low] ./ 1000;

          for b = 1:numel(depth_top{i})
              yy_box = [depth_top{i}(b) depth_bottom{i}(b) ...
                        depth_bottom{i}(b) depth_top{i}(b) depth_top{i}(b)];
              h = plot(ax,xx_box,yy_box,'Color',d_col,'LineWidth',1.1);
              if isempty(h_meas(p_count)) || ~isgraphics(h_meas(p_count))
                  h_meas(p_count) = h;
              end
          end
      end

      % -------------------------------------------------------------------
      % Format axes
      % -------------------------------------------------------------------
      xlabel(ax,[nuclide_labels{k} sprintf(' concentration \n(k atoms g^{-1})')]);
      if p_count == 1
          ylabel(ax,'Depth below surface (cm)');
      else
          ylabel(ax,'');
      end
      title(ax,nuclide_labels{k});
      set(ax,'YDir','reverse');
      set(ax,'XScale','linear');
      grid(ax,'on');
      ax.GridLineStyle = ':';
      box(ax,'on');

      % Set depth axis from the surface to the deepest sample piece for this nuclide
      all_bottoms = cell2mat(depth_bottom(valid_cols));
      if ~isempty(all_bottoms)
          y_lims(p_count,:) = [-0.1 max(all_bottoms) .* 1.05];
      else
          y_lims(p_count,:) = [-0.1 1];
      end
      ylim(ax,y_lims(p_count,:));

      % Keep concentrations positive on the display axis where possible
      x_vals = collect_x_values_katoms(pred,all_scenarios,selected,best_idx, ...
          valid_cols,N_meas,dN_meas);
      if ~isempty(x_vals)
          x_vals = x_vals(isfinite(x_vals));
          if ~isempty(x_vals)
              x_min = min([0 min(x_vals)]);
              x_max = max(x_vals);
              if x_max > x_min
                  xlim(ax,[x_min x_max .* 1.05]);
              end
          end
      end

      % Store panel diagnostics
      conc_out.nuclide(p_count) = nuclide;
      conc_out.profile_depth_cm{p_count} = profile_depth;
      conc_out.depth_top_cm{p_count} = depth_top;
      conc_out.depth_bottom_cm{p_count} = depth_bottom;
      conc_out.weights{p_count} = weights;

  end

  % Optionally apply the same depth limits to all nuclide panels. The common
  % lower limit is set by the deepest measured sample of any plotted nuclide.
  if strcmpi(y_axis_mode,'same')
      common_ylim = [-0.1 max(y_lims(:,2),[],'omitnan')];
      for p = 1:numel(conc_out.axes)
          if isgraphics(conc_out.axes(p))
              ylim(conc_out.axes(p),common_ylim);
          end
      end
      conc_out.y_lim = common_ylim;
  else
      conc_out.y_lim = y_lims;
  end
  conc_out.y_axis_mode = y_axis_mode;

  % -----------------------------------------------------------------------
  % One shared legend, outside the plotting panels
  % -----------------------------------------------------------------------
  legend_ax = conc_out.axes(1);
  legend_handles = gobjects(0);
  legend_labels = {};

  % Use dummy NaN handles so the legend is independent of which panel first
  % happened to contain each graphical object.
  legend_handles(end+1) = plot(legend_ax,NaN,NaN,'-','Color',[0.75 0.75 0.75], ...
      'LineWidth',0.8); 
  legend_labels{end+1} = 'All scenarios'; 

  if ~isempty(selected)
      legend_handles(end+1) = plot(legend_ax,NaN,NaN,'-o','Color',[0.291 0.66 0.279], ...
          'MarkerFaceColor',[0.291 0.66 0.279], ...
          'MarkerSize',3,'LineWidth',1.4); 
      legend_labels{end+1} = 'Selected consistent'; 
  end

  if isempty(selected) && ~isempty(best_idx)
      legend_handles(end+1) = plot(legend_ax,NaN,NaN,'-o','Color',[0.574,0.294,0.615], ...
          'MarkerFaceColor',[0.574,0.294,0.615], ...
          'MarkerSize',3,'LineWidth',1.8); 
      legend_labels{end+1} = 'Best fit only'; 
  end

  legend_handles(end+1) = plot(legend_ax,NaN,NaN,'-','Color',[0 0 0], ...
      'LineWidth',1.1); 
  legend_labels{end+1} = 'Measured \pm1\sigma'; 

  conc_out.legend = legend(legend_ax,legend_handles,legend_labels, ...
      'Units','normalized','Box','off');
  set(conc_out.legend,'Position',[0.80 0.43 0.19 0.16]);

  sgtitle_safe(['Predicted profile concentrations: ' sprintf(selection_label)]);

  conc_out.field = field;
  conc_out.all_scenarios = all_scenarios;
  conc_out.selected = selected;
  conc_out.best_idx = best_idx;
  conc_out.consistent = consistent;
  conc_out.selection_label = selection_label;

  if ~isempty(save_name)
      if isempty(out_dir)
          out_path = [save_name '_measuredWithPredicted_core.png'];
      else
          if ~exist(out_dir,'dir')
              mkdir(out_dir);
          end
          out_path = fullfile(out_dir,[save_name '_measuredWithPredicted_core.png']);
      end
      saveas(conc_out.fig,out_path);
      conc_out.saved_file = out_path;
  end

end


%% Plotting helper functions

function h = plot_prediction_profile(ax,pred,scen_idx,valid_cols,profile_depth,plot_col,line_width,use_marker)

  % Plot one scenario's predicted concentrations against representative
  % measurement depths. Concentrations are converted to k atoms g^-1.
  h = gobjects(1);

  if scen_idx < 1 || scen_idx > size(pred,1)
      return
  end

  this_pred = pred(scen_idx,:);
  valid = valid_cols & ~isnan(this_pred) & ~isnan(profile_depth);

  if ~any(valid)
      return
  end

  z = profile_depth(valid);
  N = this_pred(valid) ./ 1000; % atoms/g -> k atoms/g

  [z_sort,sort_idx] = sort(z);
  N_sort = N(sort_idx);

  if use_marker || numel(N_sort) == 1
      h = plot(ax,N_sort,z_sort,'-o','Color',plot_col, ...
          'MarkerFaceColor',plot_col,'MarkerSize',3,'LineWidth',line_width);
  else
      h = plot(ax,N_sort,z_sort,'-','Color',plot_col,'LineWidth',line_width);
  end

end


function x_vals = collect_x_values_katoms(pred,all_scenarios,selected,best_idx,valid_cols,N_meas,dN_meas)

  x_vals = [];

  plot_scenarios = unique([all_scenarios(:); selected(:); best_idx(:)]);

  if ~isempty(plot_scenarios)
      pred_vals = pred(plot_scenarios,valid_cols) ./ 1000;
      x_vals = [x_vals; pred_vals(:)]; 
  end

  meas_low = (N_meas(:) - dN_meas(:)) ./ 1000;
  meas_upp = (N_meas(:) + dN_meas(:)) ./ 1000;

  x_vals = [x_vals; meas_low(:); meas_upp(:)];
  x_vals = x_vals(~isnan(x_vals));

end


%% Data extraction helper functions

function [N_meas,dN_meas,valid_cols,profile_depth,depth_top,depth_bottom,weights] = ...
    get_measured_for_nuclide(data,nuclide)

  n = numel(data);

  N_meas = NaN(1,n);
  dN_meas = NaN(1,n);
  valid_cols = false(1,n);
  profile_depth = NaN(1,n);
  depth_top = cell(1,n);
  depth_bottom = cell(1,n);
  weights = cell(1,n);

  for i = 1:n

      sample = data{i};

      switch nuclide

          case 10
              N_field = 'N10';
              dN_field = 'dN10';
              flag_field = 'nuclide10';
              weight_field = 'weight10';

          case 14
              N_field = 'N14';
              dN_field = 'dN14';
              flag_field = 'nuclide14';
              weight_field = 'weight14';

          case 26
              N_field = 'N26';
              dN_field = 'dN26';
              flag_field = 'nuclide26';
              weight_field = 'weight26';

          otherwise
              error('Unsupported nuclide.');
      end

      depth_top{i} = NaN;
      depth_bottom{i} = NaN;
      weights{i} = NaN;

      has_nuclide = isfield(sample,N_field) && ~isempty(sample.(N_field)) && ...
                    all(~isnan(sample.(N_field)));

      if isfield(sample,flag_field)
          has_nuclide = has_nuclide && sample.(flag_field) == 1;
      end

      if has_nuclide
          N_meas(i) = sample.(N_field);
          dN_meas(i) = sample.(dN_field);

          [top_z,bottom_z,w] = get_nuclide_depths_cm(sample,nuclide,weight_field);

          depth_top{i} = top_z;
          depth_bottom{i} = bottom_z;
          weights{i} = w;

          % Use exactly the same nuclide-specific geometry for the
          % representative prediction depth as for the measured boxes. For
          % combined measurements this is a mineral-weighted midpoint of the
          % contributing physical pieces.
          mid_z = (top_z + bottom_z) ./ 2;

          good = isfinite(mid_z) & isfinite(w) & w > 0;
          if any(good)
              profile_depth(i) = sum(mid_z(good) .* w(good)) ./ sum(w(good));
          else
              profile_depth(i) = mean(mid_z,'omitnan');
          end

          valid_cols(i) = true;
      end
  end

end


function [top_z,bottom_z,w] = get_nuclide_depths_cm(sample,nuclide,weight_field)

  % Use nuclide-specific geometry where present. This is important for
  % combined samples where different nuclides may have been measured on
  % different physical pieces.
  switch nuclide
      case 10
          top_fields = {'top_z_10','top_z_cm','top_z'};
          bot_fields = {'bottom_z_10','bottom_z_cm','bottom_z'};

      case 14
          top_fields = {'top_z_14','top_z_cm','top_z'};
          bot_fields = {'bottom_z_14','bottom_z_cm','bottom_z'};

      case 26
          top_fields = {'top_z_26','top_z_cm','top_z'};
          bot_fields = {'bottom_z_26','bottom_z_cm','bottom_z'};
  end

  top_z = [];
  bottom_z = [];

  for i = 1:numel(top_fields)
      if isfield(sample,top_fields{i}) && isfield(sample,bot_fields{i})
          top_z = sample.(top_fields{i});
          bottom_z = sample.(bot_fields{i});
          break
      end
  end

  if isempty(top_z)
      top_z = NaN;
      bottom_z = NaN;
  end

  top_z = top_z(:)';
  bottom_z = bottom_z(:)';

  if isfield(sample,weight_field) && ~isempty(sample.(weight_field))
      w = sample.(weight_field);
      w = w(:)';
  else
      w = ones(size(top_z));
  end

  if numel(w) ~= numel(top_z)
      w = ones(size(top_z));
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

  error('No predN_* fields found in MC_results.bestfits_core.');

end


function idx = best_scenario_index(MC_results,field)

  bf = MC_results.bestfits_core;

  % Choose a matching reduced chi-squared field where possible
  if contains(field,'1014') && isfield(bf,'rChi2_1014')
      metric = bf.rChi2_1014;
  elseif contains(field,'1026') && isfield(bf,'rChi2_1026')
      metric = bf.rChi2_1026;
  elseif contains(field,'N10') && isfield(bf,'rChi2_10')
      metric = bf.rChi2_10;
  elseif contains(field,'N14') && isfield(bf,'rChi2_14')
      metric = bf.rChi2_14;
  elseif contains(field,'N26') && isfield(bf,'rChi2_26')
      metric = bf.rChi2_26;
  else
      candidates = {'rChi2_1014','rChi2_1026','rChi2_10','rChi2_14','rChi2_26'};
      metric = [];
      for i = 1:numel(candidates)
          if isfield(bf,candidates{i})
              metric = bf.(candidates{i});
              break
          end
      end
  end

  if isempty(metric)
      idx = 1;
      return
  end

  metric = metric(:)';
  metric(~isfinite(metric)) = Inf;

  if all(isinf(metric))
      idx = 1;
  else
      [~,idx] = min(metric);
  end

end


function value = get_field_by_path(s,field)

  parts = split(string(field),'.');
  value = s;

  for i = 1:numel(parts)
      this_part = char(parts(i));
      if ~isstruct(value) || ~isfield(value,this_part)
          error(['Could not find field path: ' char(string(field))]);
      end
      value = value.(this_part);
  end

end


function field = default_consistency_field(MC_results)

  % Prefer the strongest paired-nuclide consistency fields where they have
  % at least one consistent scenario. If none have a true value, fall back to
  % the strongest available field so the title still states the criterion
  % being assessed.

  candidates = { ...
      'bestfits_core.consistent_1014', ...
      'bestfits_core.consistent_1026', ...
      'bestfits_core.consistent_N10', ...
      'bestfits_core.consistent_N14', ...
      'bestfits_core.consistent_N26'};

  first_available = '';

  for i = 1:numel(candidates)
      try
          vals = get_field_by_path(MC_results,candidates{i});
          if isempty(first_available)
              first_available = candidates{i};
          end
          if any(logical(vals(:)))
              field = candidates{i};
              return
          end
      catch
      end
  end

  if ~isempty(first_available)
      field = first_available;
  else
      error('No consistency fields were found in MC_results.bestfits_core.');
  end

end


function sgtitle_safe(title_string)

  if exist('sgtitle','file') == 2
      sgtitle(title_string,'Interpreter','none');
  else
      annotation('textbox',[0 0.95 1 0.04], ...
          'String',title_string, ...
          'EdgeColor','none', ...
          'HorizontalAlignment','center', ...
          'Interpreter','none');
  end

end
