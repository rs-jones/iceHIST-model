%
% plot_out = plot_consistent_scenarios(MC_results)
% plot_out = plot_consistent_scenarios(MC_results,field)
% plot_out = plot_consistent_scenarios(MC_results,field,save_name)
% plot_out = plot_consistent_scenarios(MC_results,field,save_name,out_dir)
%
% Plots model scenarios and highlights scenarios that satisfy a chosen
% consistency criterion.
%
% This plotting helper is designed to work across the related model variants:
%
%   periods model        -> MC_results.bestfits_core
%   time-series model    -> MC_results.bestfits_core
%   one-stage core       -> MC_results.bestfits_core
%   one-stage transect   -> MC_results.bestfits_transect
%   combined runs        -> MC_results.bestfits_combined
%
% The first panel plots a model-specific parameter space. The second panel
% plots exposure/burial time. For transect results, exposure/burial time is
% summarised as the mean across transect samples for each Monte Carlo
% scenario, because each surface sample can have a different exposure history
% within the same ice-surface scenario.
%
% INPUTS
%
% MC_results    output structure from one of the model wrappers
%
% field         optional path to logical consistency field, e.g.
%                 'bestfits_core.consistent_1014'
%                 'bestfits_transect.consistent_1014'
%                 'bestfits_combined.consistent_1014'
%
% save_name     optional base filename. If supplied, the figure is saved to
%               the current working directory as [save_name '_consistentScenarios.png'].
%
% OUTPUT
%
% plot_out      structure containing figure/axis handles, the chosen field,
%               the logical consistency mask and plotted parameter arrays.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function plot_out = plot_consistent_scenarios(MC_results,field,save_name,out_dir)

  % Check inputs
  if nargin < 1 || nargin > 4
      error('plot_consistent_scenarios has wrong number of inputs!');
  end

  if ~isstruct(MC_results) || ...
          ~(isfield(MC_results,'bestfits_core') || ...
            isfield(MC_results,'bestfits_transect') || ...
            isfield(MC_results,'bestfits_combined'))
      error('MC_results must be a structure returned by one of the model wrappers.');
  end

  if nargin < 2 || isempty(field)
      field = default_consistency_field(MC_results);
  end

  if nargin < 3
      save_name = '';
  end

  if nargin < 4
      out_dir = '';
  end

  field = char(string(field));
  consistent = get_field_by_path(MC_results,field);
  consistent = logical(consistent(:))';

  n_scenarios = numel(consistent);

  % Select the results block specified by the consistency field. For
  % bestfits_combined fields, use the core block for plotting scenario
  % parameters where available, because bestfits_combined only stores the
  % combined pass/fail and misfit summaries.
  [bf,result_block] = get_results_block_for_field(MC_results,field);
  plot_bf = choose_parameter_source(MC_results,result_block);

  [x,y,xlab,ylab,param_title] = choose_parameter_axes(MC_results,plot_bf,n_scenarios);

  % Exposure/burial durations are the common comparison space across model
  % versions. For transects, summarise sample-specific values as a scenario
  % mean so that one point is plotted per Monte Carlo scenario.
  [time_exposed,exposure_label] = get_scenario_value(plot_bf,'time_exposed',n_scenarios,1/1000);
  [time_buried,burial_label] = get_scenario_value(plot_bf,'time_buried',n_scenarios,1/1000);

  if isempty(time_exposed)
      time_exposed = NaN(1,n_scenarios);
      exposure_label = 'Total exposure time (kyr)';
  else
      exposure_label = strrep(exposure_label,'time_exposed','Exposure time');
      exposure_label = [exposure_label ' (kyr)'];
  end

  if isempty(time_buried)
      time_buried = NaN(1,n_scenarios);
      burial_label = 'Total burial time (kyr)';
  else
      burial_label = strrep(burial_label,'time_buried','Burial time');
      burial_label = [burial_label ' (kyr)'];
  end

  n_consistent = sum(consistent);

  % -----------------------------------------------------------------------
  % Plot selected parameter space
  % -----------------------------------------------------------------------

  plot_out.fig = figure;
  set(plot_out.fig,'Name','Consistent model scenarios');

  plot_out.ax1 = subplot(1,2,1);
  hold(plot_out.ax1,'on');

  plot(plot_out.ax1,x,y,'.','Color',[0.65 0.65 0.65],'MarkerSize',12);

  if n_consistent > 0
      plot(plot_out.ax1,x(consistent),y(consistent),'o', ...
          'MarkerEdgeColor','k','MarkerFaceColor',[0.85 0.15 0.15], ...
          'MarkerSize',5);
  end

  xlabel(plot_out.ax1,xlab);
  ylabel(plot_out.ax1,ylab);
  title(plot_out.ax1,param_title);
  box(plot_out.ax1,'on');


  % -----------------------------------------------------------------------
  % Plot exposure/burial duration space
  % -----------------------------------------------------------------------

  plot_out.ax2 = subplot(1,2,2);
  hold(plot_out.ax2,'on');

  plot(plot_out.ax2,time_buried,time_exposed,'.','Color',[0.65 0.65 0.65], ...
      'MarkerSize',12);

  if n_consistent > 0
      plot(plot_out.ax2,time_buried(consistent),time_exposed(consistent),'o', ...
          'MarkerEdgeColor','k','MarkerFaceColor',[0.85 0.15 0.15], ...
          'MarkerSize',5);
  end

  xlabel(plot_out.ax2,burial_label);
  ylabel(plot_out.ax2,exposure_label);
  title(plot_out.ax2,'Exposure/burial durations');
  box(plot_out.ax2,'on');


  sgtitle_safe(['Predicted concentrations: ' sprintf('%s \n %d / %d consistent', ...
            field,sum(consistent),numel(consistent))]);


  % Store diagnostics
  plot_out.field = field;
  plot_out.result_block = result_block;
  plot_out.consistent = consistent;
  plot_out.n_consistent = n_consistent;
  plot_out.n_scenarios = n_scenarios;
  plot_out.x = x;
  plot_out.y = y;
  plot_out.time_exposed_ka = time_exposed;
  plot_out.time_buried_ka = time_buried;
  plot_out.x_label = xlab;
  plot_out.y_label = ylab;
  plot_out.parameter_title = param_title;

  % Optional save
  if ~isempty(save_name)
      if isempty(out_dir)
          out_path = [save_name '_consistentScenarios.png'];
      else
          if ~exist(out_dir,'dir')
              mkdir(out_dir);
          end
          out_path = fullfile(out_dir,[save_name '_consistentScenarios.png']);
      end
      saveas(plot_out.fig,out_path);
      plot_out.saved_file = out_path;
  end

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%% Local functions %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [bf,result_block] = get_results_block_for_field(MC_results,field)

  parts = split(string(field),'.');
  result_block = char(parts(1));

  if ~isfield(MC_results,result_block)
      error(['Could not find results block: ' result_block]);
  end

  bf = MC_results.(result_block);

end


function plot_bf = choose_parameter_source(MC_results,result_block)

  % bestfits_combined contains combined consistency/misfit summaries but not
  % always the full scenario diagnostics. Use the core diagnostics where
  % available, otherwise use transect diagnostics.
  if strcmpi(result_block,'bestfits_combined')

      if isfield(MC_results,'bestfits_core')
          plot_bf = MC_results.bestfits_core;
      elseif isfield(MC_results,'bestfits_transect')
          plot_bf = MC_results.bestfits_transect;
      else
          plot_bf = MC_results.bestfits_combined;
      end

  else
      plot_bf = MC_results.(result_block);
  end

end


function [x,y,xlab,ylab,param_title] = choose_parameter_axes(MC_results,bf,n_scenarios)

  % y axis: all model versions should have start time, either as the rounded
  % value actually modelled or as the original random draw.
  [y,ylab] = first_available_numeric( ...
      bf,MC_results, ...
      {'start_time_ka_rounded','start_time_ka','rand_start_t'}, ...
      {'Model start time used (ka)','Model start time (ka)','Model start time (ka)'}, ...
      n_scenarios);

  if isempty(y)
      y = 1:n_scenarios;
      ylab = 'Scenario number';
  end

  % Time-series model: threshold fraction is the primary extra parameter
  [x,xlab] = first_available_numeric( ...
      bf,MC_results, ...
      {'threshold_frac','rand_threshold_frac'}, ...
      {'Threshold fraction','Threshold fraction'}, ...
      n_scenarios);

  if ~isempty(x)
      param_title = 'Threshold / start-time space';
      return
  end

  % Periods model: exposure-window duration is the main random parameter
  model_type = '';
  if isfield(MC_results,'model_type') && ~isempty(MC_results.model_type)
      model_type = char(string(MC_results.model_type));
  end

  if strcmpi(model_type,'periods')
      [x,xlab] = first_available_numeric( ...
          bf,MC_results, ...
          {'rand_expo_duration'}, ...
          {'Exposure-period duration (kyr)'}, ...
          n_scenarios);

      if ~isempty(x)
          param_title = 'Exposure-period duration / start-time space';
          return
      end
  end

  % One-stage linear-thinning mode: thinning rate is usually the clearest first diagnostic parameter
  cover_mode = get_cover_mode(MC_results,bf);

  if strcmpi(cover_mode,'linear_thinning')
      [x,xlab] = first_available_numeric( ...
          bf,MC_results, ...
          {'thinning_rate_mka','rand_thinning_rate'}, ...
          {'Thinning rate (m ka^{-1})','Thinning rate (m ka^{-1})'}, ...
          n_scenarios);

      if ~isempty(x)
          param_title = 'Thinning-rate / start-time space';
          return
      end
  end

  % One-stage constant-cover mode: plot the duration of the final state. This
  % is the recent exposure duration if final_state = exposed, or recent
  % burial duration if final_state = buried.
  final_state = get_final_state(MC_results,bf);

  if strcmpi(final_state,'buried')
      [x,xlab] = first_available_numeric( ...
          bf,MC_results, ...
          {'burial_duration_ka_rounded','burial_duration_ka','rand_final_duration','rand_burial_duration'}, ...
          {'Recent burial duration used (kyr)','Recent burial duration (kyr)','Recent burial duration (kyr)','Burial duration (kyr)'}, ...
          n_scenarios);
      if ~isempty(x)
          param_title = 'Burial-duration / start-time space';
          return
      end
  else
      [x,xlab] = first_available_numeric( ...
          bf,MC_results, ...
          {'exposure_duration_ka_rounded','exposure_duration_ka','rand_final_duration','rand_exposure_duration','rand_expo_duration'}, ...
          {'Recent exposure duration used (kyr)','Recent exposure duration (kyr)','Recent exposure duration (kyr)','Exposure duration (kyr)','Exposure duration (kyr)'}, ...
          n_scenarios);
      if ~isempty(x)
          param_title = 'Exposure-duration / start-time space';
          return
      end
  end

  % Periods model fallback
  [x,xlab] = first_available_numeric( ...
      bf,MC_results, ...
      {'rand_expo_duration','rand_exposure_duration'}, ...
      {'Exposure-period duration (kyr)','Exposure-period duration (kyr)'}, ...
      n_scenarios);

  if ~isempty(x)
      param_title = 'Exposure-duration / start-time space';
      return
  end

  % Last-resort fallback: use burial time on x and scenario number or start
  % time on y. This avoids failing for related model outputs that do not yet
  % carry the newer random-parameter field names.
  [x,xlab] = get_scenario_value(bf,'time_buried',n_scenarios,1/1000);

  if ~isempty(x)
      xlab = 'Burial time (kyr)';
      param_title = 'Burial-time / start-time space';
  else
      x = 1:n_scenarios;
      xlab = 'Scenario number';
      param_title = 'Scenario space';
  end

end


function [value,label] = first_available_numeric(bf,MC_results,candidates,labels,n_scenarios)

  value = [];
  label = '';

  for i = 1:numel(candidates)

      if isfield(bf,candidates{i})
          candidate_value = bf.(candidates{i});
      elseif isfield(MC_results,candidates{i})
          candidate_value = MC_results.(candidates{i});
      else
          continue
      end

      [candidate_value,this_label] = normalise_scenario_vector(candidate_value,n_scenarios,1,candidates{i});

      if isempty(candidate_value)
          continue
      end

      value = candidate_value;
      label = labels{i};

      % If this was a matrix summarised across samples, make that explicit
      if contains(this_label,'mean across samples')
          label = [label ' (mean across samples)'];
      end

      return
  end

end


function [value,label] = get_scenario_value(s,field_name,n_scenarios,scale)

  value = [];
  label = '';

  if ~isfield(s,field_name)
      return
  end

  [value,label] = normalise_scenario_vector(s.(field_name),n_scenarios,scale,field_name);

end


function [value,label] = normalise_scenario_vector(raw_value,n_scenarios,scale,field_name)

  value = [];
  label = field_name;

  if nargin < 3 || isempty(scale)
      scale = 1;
  end

  if isempty(raw_value) || iscell(raw_value) || ischar(raw_value) || isstring(raw_value)
      return
  end

  raw_value = double(raw_value);

  if isvector(raw_value)

      raw_value = raw_value(:)';

      if isscalar(raw_value) && n_scenarios > 1
          raw_value = repmat(raw_value,1,n_scenarios);
      end

      if numel(raw_value) == n_scenarios
          value = raw_value .* scale;
      end

      return
  end

  % Transect outputs may be n_scenarios x n_samples or n_samples x
  % n_scenarios. Summarise by the mean across samples so that the plotting
  % function has one value per scenario.
  if size(raw_value,1) == n_scenarios
      value = nanmean_local(raw_value,2)' .* scale;
      label = [field_name ' mean across samples'];
  elseif size(raw_value,2) == n_scenarios
      value = nanmean_local(raw_value,1) .* scale;
      label = [field_name ' mean across samples'];
  end

end


function m = nanmean_local(x,dim)

  valid = ~isnan(x);
  x(~valid) = 0;

  n = sum(valid,dim);
  m = sum(x,dim) ./ n;
  m(n == 0) = NaN;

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

  % Choose a field that exists and has at least one consistent scenario.
  % Paired-nuclide consistency is preferred where available. If no field has
  % any true values, use the first available field so the figure still shows
  % all scenarios and the user can see the parameter space.
  result_blocks = {'bestfits_combined','bestfits_core','bestfits_transect'};
  consistency_fields = {'accepted_all','accepted_1014','accepted_1026','accepted_N10','accepted_N14','accepted_N26', ...
      'consistent_1014','consistent_1026','consistent_N10','consistent_N14','consistent_N26'};

  first_available = '';

  for rb = 1:numel(result_blocks)

      if ~isfield(MC_results,result_blocks{rb})
          continue
      end

      for cf = 1:numel(consistency_fields)

          candidate = [result_blocks{rb} '.' consistency_fields{cf}];

          try
              vals = get_field_by_path(MC_results,candidate);

              if isempty(first_available)
                  first_available = candidate;
              end

              if any(logical(vals(:)))
                  field = candidate;
                  return
              end

          catch
              % Field not present in this model version; try next candidate
          end

      end
  end

  if ~isempty(first_available)
      field = first_available;
  else
      error('No consistency fields were found in MC_results.');
  end

end


function mode = get_cover_mode(MC_results,bf)

  mode = '';

  if isfield(MC_results,'cover_mode')
      mode = char(string(MC_results.cover_mode));
  elseif isfield(bf,'cover_mode') && ~isempty(bf.cover_mode)
      if iscell(bf.cover_mode)
          mode = char(string(bf.cover_mode{1}));
      else
          mode = char(string(bf.cover_mode));
      end
  elseif isfield(MC_results,'model_type') && strcmpi(MC_results.model_type,'onestage')
      mode = 'constant';
  end

end


function state = get_final_state(MC_results,bf)

  state = 'exposed';

  if isfield(MC_results,'final_state')
      state = char(string(MC_results.final_state));
  elseif isfield(bf,'final_state') && ~isempty(bf.final_state)
      if iscell(bf.final_state)
          state = char(string(bf.final_state{1}));
      else
          state = char(string(bf.final_state));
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
