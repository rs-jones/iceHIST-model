%
% hist_out = plot_parameter_histograms(MC_results)
% hist_out = plot_parameter_histograms(MC_results,field)
% hist_out = plot_parameter_histograms(MC_results,field,save_name)
% hist_out = plot_parameter_histograms(MC_results,field,save_name,out_dir)
%
% Plots histograms of model parameters. All Monte Carlo scenarios are shown,
% and scenarios satisfying the chosen consistency criterion are overlaid.
%
% This helper is intended to work across the related model variants:
%
%   periods model        -> MC_results.bestfits_core
%   time-series model    -> MC_results.bestfits_core
%   one-stage core       -> MC_results.bestfits_core
%   one-stage transect   -> MC_results.bestfits_transect
%   combined runs        -> MC_results.bestfits_combined
%
% The parameter panels are chosen dynamically from the fields present in
% MC_results and, for the one-stage model, from MC_results.cover_mode. This
% avoids showing linear-thinning parameters for constant-cover runs, or
% threshold parameters for non-time-series runs.
%
% For transect outputs, sample-specific quantities such as exposure time are
% summarised as the mean across transect samples for each Monte Carlo
% scenario.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function hist_out = plot_parameter_histograms(MC_results,field,save_name,out_dir)

  % Check inputs
  if nargin < 1 || nargin > 4
      error('plot_parameter_histograms has wrong number of inputs!');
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

  [~,result_block] = get_results_block_for_field(MC_results,field);
  bf = choose_parameter_source(MC_results,result_block);

  % Determine model flavour
  model_type = get_text_field(MC_results,'model_type','');
  cover_mode = get_text_field(MC_results,'cover_mode','');

  is_onestage = strcmpi(model_type,'onestage') || ~isempty(cover_mode);
  is_constant_onestage = is_onestage && strcmpi(cover_mode,'constant');
  is_linear_onestage = is_onestage && strcmpi(cover_mode,'linear_thinning');

  % Build parameter list. Prefer fields stored in the selected bestfits block
  % because those include rounded/modelled values where relevant. Shared
  % random arrays remain stored at the top level of MC_results.
  params = {};
  labels = {};

  % -----------------------------------------------------------------------
  % Time-series-specific threshold parameters
  % -----------------------------------------------------------------------
  if isfield(MC_results,'rand_threshold_frac') || ...
          isfield(bf,'threshold_frac') || isfield(bf,'threshold')
      add_param('threshold_frac','Threshold fraction');
      add_param('threshold','Threshold value');
      add_top_param('rand_threshold_frac','Threshold fraction');
  end

  % -----------------------------------------------------------------------
  % Parameters common to most model variants
  % -----------------------------------------------------------------------
  add_param('start_time_ka_rounded','Rounded start time (ka)');
  add_param('start_time_ka','Sampled start time (ka)');
  add_top_param('rand_start_t','Model start time (ka)');

  % -----------------------------------------------------------------------
  % One-stage constant-cover or simple duration parameters
  % -----------------------------------------------------------------------
  if is_constant_onestage || ...
          isfield(bf,'final_duration_ka') || ...
          isfield(bf,'exposure_duration_ka') || ...
          isfield(bf,'burial_duration_ka')

      add_param('final_duration_ka_rounded','Final-state duration used (kyr)');
      add_param('final_duration_ka','Final-state duration kyrka)');

      add_param('exposure_duration_ka_rounded','Exposure duration used (kyr)');
      add_param('exposure_duration_ka','Exposure duration (kyr)');

      add_param('burial_duration_ka_rounded','Burial duration used (kyr)');
      add_param('burial_duration_ka','Burial duration (kyr)');

      add_top_param('rand_final_duration','Final-state duration (kyr)');
      add_top_param('rand_exposure_duration','Exposure duration (kyr)');
      add_top_param('rand_burial_duration','Burial duration (kyr)');

      add_top_param('rand_cover_depth','Cover depth (m)');
  end

  % Periods-model duration parameter. This is deliberately separate from the
  % one-stage duration labels because the periods model uses a repeated
  % exposure-window duration rather than one final-state duration.
  add_top_param('rand_expo_duration','Exposure-window duration (kyr)');

  % -----------------------------------------------------------------------
  % One-stage linear-thinning parameters
  % -----------------------------------------------------------------------
  if is_linear_onestage || isfield(bf,'thinning_rate_mka') || ...
          isfield(MC_results,'rand_thinning_rate')

      add_param('thinning_rate_mka','Thinning rate (m ka^{-1})');
      add_param('thinning_end_ka_rounded','Thinning-end time used (ka)');
      add_param('thinning_end_ka','Thinning-end time (ka)');

      add_top_param('rand_thinning_rate','Thinning rate (m ka^{-1})');
      add_top_param('rand_thinning_end','Thinning-end time (ka)');
      add_top_param('rand_initial_ice_surface','Initial ice surface (m)');
  end

  % -----------------------------------------------------------------------
  % Exposure/burial totals and cover diagnostics
  % -----------------------------------------------------------------------
  add_param_scaled('time_exposed',1/1000,'Exposure time (kyr)');
  add_param_scaled('time_buried',1/1000,'Burial time (kyr)');

  add_param('max_cover_depth_m','Maximum cover depth (m)');
  add_param('min_cover_depth_m','Minimum cover depth (m)');

  % -----------------------------------------------------------------------
  % Optional snow, erosion and other common nuisance parameters
  % -----------------------------------------------------------------------
  add_top_param('rand_snow_depth','Snow depth (m)');
  add_top_param('rand_subaerial_ero','Subaerial erosion (mm ka^{-1})');
  add_top_param('rand_subglacial_ero','Subglacial erosion (mm ka^{-1})');
  add_top_param('rand_frac_buried','Fraction buried');

  % Remove duplicate parameter labels while preserving order
  [params,labels] = remove_duplicate_labels(params,labels);

  if isempty(params)
      error('No recognised model parameter fields were found to plot.');
  end

  n_params = numel(params);
  n_cols = min(3,n_params);
  n_rows = ceil(n_params ./ n_cols);

  hist_out.fig = figure;
  set(hist_out.fig,'Name','Model parameter histograms');

  hist_out.axes = gobjects(1,n_params);

  for i = 1:n_params

      hist_out.axes(i) = subplot(n_rows,n_cols,i);
      hold(hist_out.axes(i),'on');

      x = params{i};
      x = x(:)';
      x_all = x(~isnan(x));

      if ~isempty(x_all)
          histogram(hist_out.axes(i),x_all, ...
              'FaceColor',[0.65 0.65 0.65], ...
              'EdgeColor','none', ...
              'FaceAlpha',0.5);
      end

      if any(consistent)
          x_consistent = x(consistent);
          x_consistent = x_consistent(~isnan(x_consistent));

          if ~isempty(x_consistent)
              histogram(hist_out.axes(i),x_consistent, ...
                  'FaceColor',[0.85 0.15 0.15], ...
                  'EdgeColor','none', ...
                  'FaceAlpha',0.65);
          end
      end

      xlabel(hist_out.axes(i),labels{i});
      ylabel(hist_out.axes(i),'Count');
      box(hist_out.axes(i),'on');
  end

  sgtitle_safe(['Predicted concentrations: ' sprintf('%s \n %d / %d consistent', ...
              field,sum(consistent),numel(consistent))]);

  hist_out.field = field;
  hist_out.result_block = result_block;
  hist_out.consistent = consistent;
  hist_out.params = params;
  hist_out.labels = labels;

  if ~isempty(save_name)
      if isempty(out_dir)
          out_path = [save_name '_parameterHistograms.png'];
      else
          if ~exist(out_dir,'dir')
              mkdir(out_dir);
          end
          out_path = fullfile(out_dir,[save_name '_parameterHistograms.png']);
      end
      saveas(hist_out.fig,out_path);
      hist_out.saved_file = out_path;
  end


  %% Nested helpers

  function add_param(field_name,label)

      if isfield(bf,field_name)
          [v,this_label] = normalise_scenario_vector(bf.(field_name),n_scenarios,1,field_name);
          append_param(v,this_label,label);
      elseif isfield(MC_results,field_name)
          [v,this_label] = normalise_scenario_vector(MC_results.(field_name),n_scenarios,1,field_name);
          append_param(v,this_label,label);
      end

  end

  function add_param_scaled(field_name,scale,label)

      if isfield(bf,field_name)
          [v,this_label] = normalise_scenario_vector(bf.(field_name),n_scenarios,scale,field_name);
          append_param(v,this_label,label);
      elseif isfield(MC_results,field_name)
          [v,this_label] = normalise_scenario_vector(MC_results.(field_name),n_scenarios,scale,field_name);
          append_param(v,this_label,label);
      end

  end

  function add_top_param(field_name,label)

      if isfield(MC_results,field_name)
          [v,~] = normalise_scenario_vector(MC_results.(field_name),n_scenarios,1,field_name);
          if ~isempty(v)
              params{end+1} = v;
              labels{end+1} = label;
          end
      end

  end

  function append_param(v,this_label,label)

      if ~isempty(v)
          params{end+1} = v;

          if contains(this_label,'mean across samples')
              labels{end+1} = [label ' (mean across samples)'];
          else
              labels{end+1} = label;
          end
      end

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

  candidates = {};
  result_blocks = {'bestfits_combined','bestfits_core','bestfits_transect'};
  consistency_fields = {'accepted_all','accepted_1014','accepted_1026','accepted_N10','accepted_N14','accepted_N26','consistent_1014','consistent_1026','consistent_N10','consistent_N14','consistent_N26'};

  for rb = 1:numel(result_blocks)
      if isfield(MC_results,result_blocks{rb})
          for cf = 1:numel(consistency_fields)
              candidates{end+1} = [result_blocks{rb} '.' consistency_fields{cf}]; %#ok<AGROW>
          end
      end
  end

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
      error('No consistency fields were found in MC_results.');
  end

end


function txt = get_text_field(s,field_name,default_txt)

  txt = default_txt;

  if isfield(s,field_name) && ~isempty(s.(field_name))
      txt = char(string(s.(field_name)));
  end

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

      if isempty(value) || all(isnan(value))
          value = [];
      end

      return
  end

  if size(raw_value,1) == n_scenarios
      value = nanmean_local(raw_value,2)' .* scale;
      label = [field_name ' mean across samples'];
  elseif size(raw_value,2) == n_scenarios
      value = nanmean_local(raw_value,1) .* scale;
      label = [field_name ' mean across samples'];
  end

  if isempty(value) || all(isnan(value))
      value = [];
  end

end


function m = nanmean_local(x,dim)

  valid = ~isnan(x);
  x(~valid) = 0;

  n = sum(valid,dim);
  m = sum(x,dim) ./ n;
  m(n == 0) = NaN;

end


function [params_out,labels_out] = remove_duplicate_labels(params_in,labels_in)

  params_out = {};
  labels_out = {};
  seen = {};

  for i = 1:numel(labels_in)

      label_key = regexprep(lower(labels_in{i}),'\s+',' ');

      if any(strcmp(seen,label_key))
          continue
      end

      seen{end+1} = label_key; 
      params_out{end+1} = params_in{i};
      labels_out{end+1} = labels_in{i}; 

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
