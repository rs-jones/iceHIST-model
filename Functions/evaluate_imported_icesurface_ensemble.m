%
% ensemble_results = evaluate_imported_icesurface_ensemble(data_type,model_data,model_inputs,model_interval,eval_options)
%
% Likelihood-weighted evaluation of an imported IceSurface ensemble.
%
% This is deliberately not an MCMC sampler. Each imported ice-surface history
% is evaluated once, assigned a Gaussian log-likelihood using the existing
% formal-fit machinery, and converted to a posterior weight under equal prior
% weights for ensemble members.
%
% Supported data_type values:
%   'core'
%   'transect'
%   'core_transect' or 'core+transect'
%
% model_inputs must contain:
%   model_inputs.ice_history_mode = 'imported'
%   model_inputs.imported_ice_surface, ice_surface_history, or ice_surface
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function ensemble_results = evaluate_imported_icesurface_ensemble(data_type,model_data,model_inputs,model_interval,eval_options)

  if nargin < 4 || isempty(model_interval)
      model_interval = 1000;
  end
  if nargin < 5 || isempty(eval_options)
      eval_options = struct();
  end

  data_type = lower(char(data_type));
  data_type = strrep(data_type,'+','_');


  if ~any(strcmp(data_type,{'core','transect','core_transect'}))
      error('Imported ensemble evaluation currently supports data_type = core, transect, or core_transect.');
  end

  if ~isfield(model_inputs,'ice_history_mode') || isempty(model_inputs.ice_history_mode)
      model_inputs.ice_history_mode = 'imported';
  end
  model_inputs.ice_history_mode = 'imported';

  if ~isfield(model_inputs,'acceptance_mode') || isempty(model_inputs.acceptance_mode)
      model_inputs.acceptance_mode = 'likelihood';
  end
  if ~isfield(model_inputs,'combine_mode') || isempty(model_inputs.combine_mode)
      model_inputs.combine_mode = 'all';
  end
  if ~isfield(model_inputs,'nuclides') || isempty(model_inputs.nuclides)
      model_inputs.nuclides = ["10Be","14C","26Al"];
  end

  imported_source = get_imported_source(model_inputs);
  n_members = get_imported_ensemble_size(imported_source);

  start_time_yr = choose_common_start_time(imported_source,model_inputs,eval_options,model_interval);
  lowstand_threshold_m = get_option(eval_options,'lowstand_threshold_m', ...
      get_field_default(model_inputs,'lowstand_threshold_m',50));

  store_member_results = get_option(eval_options,'store_member_results',false);

  logL_all = NaN(n_members,1);
  chi2_all = NaN(n_members,1);
  rchi2_all = NaN(n_members,1);
  accepted_all = false(n_members,1);
  min_ice_surface_m = NaN(n_members,1);
  max_ice_surface_m = NaN(n_members,1);
  time_min_ice_surface_ka = NaN(n_members,1);
  lowstand_duration_ka = NaN(n_members,1);
  time_exposed_ka = NaN(n_members,1);
  time_buried_ka = NaN(n_members,1);

  member_name = cell(n_members,1);
  member_short_name = cell(n_members,1);
  history_time_cells = cell(n_members,1);
  history_ice_cells = cell(n_members,1);

  if store_member_results
      member_results = cell(n_members,1);
  else
      member_results = {};
  end

  for ii = 1:n_members

      scenario_params = struct();
      scenario_params.imported_index = ii;

      if ~isempty(start_time_yr)
          scenario_params.start_time_ka = start_time_yr ./ 1000;
      end

      switch data_type

          case 'core'
              result = evaluate_scenario_icesurface_core(model_data,model_inputs,scenario_params,model_interval);

          case 'transect'
              result = evaluate_scenario_icesurface_transect(model_data,model_inputs,scenario_params,model_interval);

          case 'core_transect'
              result = evaluate_scenario_icesurface_core_transect(model_data,model_inputs,scenario_params,model_interval);

      end

      logL_all(ii) = result.logL_all;
      chi2_all(ii) = result.chi2_all;
      rchi2_all(ii) = result.rchi2_all;
      accepted_all(ii) = logical(result.accepted_all);

      if strcmp(data_type,'core')
          bf_for_diag = result.bestfits_core;
      else
          bf_for_diag = result.bestfits_transect;
      end

      time_exposed_ka(ii) = get_scalar_field(bf_for_diag,'time_exposed',NaN) ./ 1000;
      time_buried_ka(ii) = get_scalar_field(bf_for_diag,'time_buried',NaN) ./ 1000;

      history_inputs = model_inputs;
      history_inputs.ice_history_mode = 'imported';
      history_inputs.rand_imported_index = ii;
      if ~isempty(start_time_yr)
          history_inputs.rand_start_t = start_time_yr ./ 1000;
      end

      try
          ice_history = make_ice_surface_history(history_inputs,1,model_interval);
          history_time_cells{ii} = ice_history.time(:);
          history_ice_cells{ii} = ice_history.ice_surface_m(:);
          [min_ice_surface_m(ii),max_ice_surface_m(ii),time_min_ice_surface_ka(ii),lowstand_duration_ka(ii)] = ...
              summarise_ice_history_local(ice_history,lowstand_threshold_m);
      catch
          history_time_cells{ii} = [];
          history_ice_cells{ii} = [];
      end

      imported_member = select_imported_history(imported_source,ii);
      member_name{ii} = get_field_default(imported_member,'name',sprintf('History %d',ii));
      member_short_name{ii} = make_member_short_name(imported_member,ii);

      if store_member_results
          member_results{ii} = result;
      end

  end

  posterior_weight = normalise_log_weights(logL_all);
  sort_weight = posterior_weight;
  sort_weight(~isfinite(sort_weight)) = -Inf;
  [~,order] = sort(sort_weight,'descend');
  rank = NaN(n_members,1);
  rank(order) = (1:n_members)';

  member_index = (1:n_members)';
  summary_table = table(member_index,member_name,member_short_name,logL_all,chi2_all,rchi2_all, ...
      accepted_all,posterior_weight,rank,min_ice_surface_m,max_ice_surface_m, ...
      time_min_ice_surface_ka,lowstand_duration_ka,time_exposed_ka,time_buried_ka);

  ranked_table = summary_table(order,:);

  ensemble_results = struct();
  ensemble_results.model_family = 'icesurface';
  ensemble_results.analysis_type = 'likelihood_weighted_imported_ensemble';
  ensemble_results.data_type = data_type;
  ensemble_results.model_interval = model_interval;
  ensemble_results.model_inputs = model_inputs;
  ensemble_results.n_members = n_members;
  ensemble_results.start_time_yr = start_time_yr;
  ensemble_results.start_time_ka = start_time_yr ./ 1000;
  ensemble_results.lowstand_threshold_m = lowstand_threshold_m;
  ensemble_results.member_table = summary_table;
  ensemble_results.ranked_table = ranked_table;
  ensemble_results.posterior_weight = posterior_weight;

  if any(isfinite(posterior_weight))
      ensemble_results.best_member_index = ranked_table.member_index(1);
      ensemble_results.best_member_name = ranked_table.member_name{1};
      ensemble_results.best_member_logL_all = ranked_table.logL_all(1);
  else
      ensemble_results.best_member_index = NaN;
      ensemble_results.best_member_name = 'No finite-likelihood member';
      ensemble_results.best_member_logL_all = NaN;
      warning('Imported ensemble evaluation produced no finite posterior weights.');
  end

  ensemble_results.member_results = member_results;
  ensemble_results.history.time_yr = history_time_cells;
  ensemble_results.history.ice_surface_m = history_ice_cells;

  [history_matrix,common_time] = histories_to_matrix(history_time_cells,history_ice_cells);
  ensemble_results.history.common_time_yr = common_time;
  ensemble_results.history.ice_surface_matrix_m = history_matrix;

  ensemble_results.weighted_summary = build_weighted_summary(summary_table,posterior_weight);

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%% Local helpers %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function imported_source = get_imported_source(model_inputs)

  if isfield(model_inputs,'imported_ice_surface')
      imported_source = model_inputs.imported_ice_surface;
  elseif isfield(model_inputs,'ice_surface_history')
      imported_source = model_inputs.ice_surface_history;
  elseif isfield(model_inputs,'ice_surface')
      imported_source = model_inputs.ice_surface;
  else
      error('Imported ensemble evaluation requires model_inputs.imported_ice_surface, ice_surface_history, or ice_surface.');
  end

end


function n = get_imported_ensemble_size(imported_source)

  if iscell(imported_source)
      n = numel(imported_source);
  elseif isstruct(imported_source)
      n = numel(imported_source);
  else
      error('Imported ice-surface source must be a structure, structure array, or cell array.');
  end

  if n < 1
      error('Imported ice-surface ensemble is empty.');
  end

end


function imported_history = select_imported_history(imported_source,idx)

  if iscell(imported_source)
      imported_history = imported_source{idx};
  elseif isstruct(imported_source)
      imported_history = imported_source(idx);
  else
      error('Imported ice-surface source must be a structure, structure array, or cell array.');
  end

  if ~isstruct(imported_history)
      error('Selected imported history must be a structure.');
  end

end


function start_time_yr = choose_common_start_time(imported_source,model_inputs,eval_options,model_interval)

  if isfield(eval_options,'start_time_ka') && ~isempty(eval_options.start_time_ka)
      start_time_yr = round_to_not_older(eval_options.start_time_ka .* 1000,model_interval);
      return
  end

  if isfield(eval_options,'start_time_yr') && ~isempty(eval_options.start_time_yr)
      start_time_yr = round_to_not_older(eval_options.start_time_yr,model_interval);
      return
  end

  if isfield(model_inputs,'start_time_ka') && ~isempty(model_inputs.start_time_ka)
      start_time_yr = round_to_not_older(model_inputs.start_time_ka .* 1000,model_interval);
      return
  end

  if isfield(model_inputs,'start_time_yr') && ~isempty(model_inputs.start_time_yr)
      start_time_yr = round_to_not_older(model_inputs.start_time_yr,model_interval);
      return
  end

  start_time_policy = lower(char(get_option(eval_options,'start_time_policy','common_oldest')));

  switch start_time_policy

      case 'common_oldest'

          n_members = get_imported_ensemble_size(imported_source);
          max_times = NaN(n_members,1);
          for ii = 1:n_members
              h = select_imported_history(imported_source,ii);
              [t,~] = get_imported_time_surface(h);
              max_times(ii) = max(t);
          end
          start_time_yr = round_to_not_older(min(max_times),model_interval);

      case 'member_oldest'

          % Leave empty so each member uses its own oldest available time
          start_time_yr = [];

      otherwise

          error('Unsupported start_time_policy "%s". Use common_oldest or member_oldest.',start_time_policy);

  end

end


function t = round_to_not_older(t,model_interval)

  if isempty(t)
      return
  end

  if isempty(model_interval) || model_interval <= 0
      return
  end

  t = floor(t ./ model_interval) .* model_interval;
  if t <= 0
      t = model_interval;
  end

end


function [time_yr,ice_surface_m] = get_imported_time_surface(h)

  if isfield(h,'data') && size(h.data,2) >= 2
      time_yr = h.data(:,1);
      ice_surface_m = h.data(:,2);
  elseif isfield(h,'time') && isfield(h,'ice_surface_m')
      time_yr = h.time(:);
      ice_surface_m = h.ice_surface_m(:);
  elseif isfield(h,'time_yr') && isfield(h,'ice_surface_m')
      time_yr = h.time_yr(:);
      ice_surface_m = h.ice_surface_m(:);
  else
      error('Could not identify time and ice-surface fields for imported member.');
  end

  valid = ~isnan(time_yr) & ~isnan(ice_surface_m);
  time_yr = time_yr(valid);
  ice_surface_m = ice_surface_m(valid);

end


function weights = normalise_log_weights(logL)

  weights = NaN(size(logL));
  finite = isfinite(logL);

  if ~any(finite)
      return
  end

  logw = logL(finite) - max(logL(finite));
  w = exp(logw);
  sw = sum(w);

  if sw <= 0 || ~isfinite(sw)
      return
  end

  weights(finite) = w ./ sw;

end


function [min_ice,max_ice,time_min_ka,lowstand_duration_ka] = summarise_ice_history_local(ice_history,lowstand_threshold_m)

  ice = ice_history.ice_surface_m(:);
  time = ice_history.time(:);

  [min_ice,idx_min] = min(ice);
  max_ice = max(ice);
  time_min_ka = time(idx_min) ./ 1000;

  if isfield(ice_history,'interval_time') && numel(ice_history.interval_time) == numel(ice)
      interval_time = ice_history.interval_time(:);
  elseif numel(time) > 1
      interval_time = [abs(diff(time)); 0];
  else
      interval_time = 0;
  end

  lowstand_duration_ka = sum(interval_time(ice <= lowstand_threshold_m)) ./ 1000;

end


function [M,common_time] = histories_to_matrix(time_cells,ice_cells)

  M = [];
  common_time = [];

  if isempty(time_cells)
      return
  end

  if isempty(time_cells{1})
      return
  end

  common_time = time_cells{1}(:);
  n = numel(time_cells);

  for ii = 1:n
      if isempty(time_cells{ii}) || numel(time_cells{ii}) ~= numel(common_time) || ...
              any(time_cells{ii}(:) ~= common_time)
          M = [];
          common_time = [];
          return
      end
  end

  M = NaN(numel(common_time),n);
  for ii = 1:n
      M(:,ii) = ice_cells{ii}(:);
  end

end


function weighted_summary = build_weighted_summary(summary_table,weights)

  weighted_summary = struct();

  fields = {'min_ice_surface_m','max_ice_surface_m','time_min_ice_surface_ka', ...
      'lowstand_duration_ka','time_exposed_ka','time_buried_ka'};

  for ff = 1:numel(fields)
      field_name = fields{ff};
      x = summary_table.(field_name);
      weighted_summary.(field_name).weighted_mean = weighted_mean_local(x,weights);
      weighted_summary.(field_name).p2p5 = weighted_quantile_local(x,weights,0.025);
      weighted_summary.(field_name).median = weighted_quantile_local(x,weights,0.5);
      weighted_summary.(field_name).p97p5 = weighted_quantile_local(x,weights,0.975);
  end

end


function m = weighted_mean_local(x,w)

  valid = isfinite(x) & isfinite(w) & w > 0;
  if ~any(valid)
      m = NaN;
      return
  end

  x = x(valid);
  w = w(valid);
  m = sum(x(:).*w(:)) ./ sum(w(:));

end


function q = weighted_quantile_local(x,w,p)

  % Robust weighted quantile for likelihood-weighted imported ensembles
  %
  % This is a discrete ensemble posterior, so the quantile is calculated as
  % the inverse empirical weighted CDF.

  q = NaN(size(p));

  valid = isfinite(x) & isfinite(w) & w > 0;
  if ~any(valid)
      return
  end

  x = x(valid);
  w = w(valid);

  [x,idx] = sort(x(:));
  w = w(idx);
  w = w(:);

  total_w = sum(w);
  if ~isfinite(total_w) || total_w <= 0
      return
  end

  cw = cumsum(w) ./ total_w;
  cw(end) = 1; % guard against round-off slightly below one

  for kk = 1:numel(p)

      pp = p(kk);
      if ~isfinite(pp)
          continue
      end

      pp = min(max(pp,0),1);
      jj = find(cw >= pp,1,'first');

      if isempty(jj)
          q(kk) = x(end);
      else
          q(kk) = x(jj);
      end

  end

end




function short_name = make_member_short_name(~,idx)

  % Use neutral history labels for plotted/table short names. The fuller
  % imported member name is still stored in member_name; member_short_name is
  % reserved for compact, consistent rank labels.
  short_name = sprintf('History_%d',idx);

end


function value = get_scalar_field(s,field_name,default_value)

  value = default_value;
  if isstruct(s) && isfield(s,field_name) && ~isempty(s.(field_name))
      value = s.(field_name);
      value = value(1);
  end

end


function value = get_field_default(s,field_name,default_value)

  value = default_value;
  if isstruct(s) && isfield(s,field_name) && ~isempty(s.(field_name))
      value = s.(field_name);
  end

end


function value = get_option(s,field_name,default_value)

  value = default_value;
  if isstruct(s) && isfield(s,field_name) && ~isempty(s.(field_name))
      value = s.(field_name);
  end

end
