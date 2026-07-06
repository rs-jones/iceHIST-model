%
% exposed_or_not = one_stage_logical(t_exposed,t_buried,final_state)
% exposed_or_not = one_stage_logical(t_exposed,t_buried,final_state,model_interval)
% exposed_or_not = one_stage_logical(t_exposed,t_buried,stage_order,model_interval)
%
% Creates a logical record of time intervals that are either exposed or
% buried based on a simple one-transition exposure/burial history:
%
%   1 = exposed
%   0 = buried
%
% The phrase "one-stage" here means that the model has one free duration 
% for the recent/final state, and at most one transition between exposure 
% and burial. The history can therefore be:
%
%   older burial  -> recent exposure    final_state = 'exposed'
%   older exposure -> recent burial     final_state = 'buried'
%
% or can be passed explicitly as:
%
%   stage_order = ["burial","exposure"]
%   stage_order = ["exposure","burial"]
%
% t_exposed is the total duration of exposure, in years.
%
% t_buried is the total duration of burial, in years.
%
% final_state controls the state at collection / present:
%
%   'exposed' : samples are exposed at collection
%   'buried'  : samples are buried under ice/snow at collection
%
% model_interval is the time step for the full-resolution exposure/burial
% history, in years. It must be 10, 100 or 1000 years.
%
% The output structure contains both:
%
%   exposed_or_not.logical                  full model-interval logical
%   exposed_or_not.time                     full time nodes, oldest to present
%   exposed_or_not.interval_time            full interval durations
%
% and:
%
%   exposed_or_not.reduced_logical          consecutive equal states collapsed
%   exposed_or_not.reduced_time             start time of each reduced interval
%   exposed_or_not.reduced_interval_time    duration of each reduced interval
%
% The full arrays include a final present-day node. The corresponding final
% interval_time is set to zero.
%
% This function only defines the exposure/burial state through time. Cover
% depth is built by the model engine. For the one-stage model, two cover
% modes are intended:
%
%   1. constant cover depth during the burial interval
%   2. time-varying cover from a separate linear ice-surface/thinning model
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function exposed_or_not = one_stage_logical(t_exposed,t_buried,final_state_or_order,model_interval)

  % ----------------------------
  % Check inputs
  % ----------------------------
  if (nargin < 3 || nargin > 4)
      error('one_stage_logical has the wrong number of inputs!');
  end

  if (nargin < 4) || isempty(model_interval)
      model_interval = 1000;
  end

  if (model_interval ~= 1000 && model_interval ~= 100 && model_interval ~= 10)
      error('model_interval must be 10, 100 or 1000 years!');
  end

  if ~isscalar(t_exposed) || isnan(t_exposed) || t_exposed < 0
      error('t_exposed must be a non-negative scalar in years.');
  end

  if ~isscalar(t_buried) || isnan(t_buried) || t_buried < 0
      error('t_buried must be a non-negative scalar in years.');
  end

  if (t_exposed + t_buried) <= 0
      error('At least one of t_exposed or t_buried must be greater than zero.');
  end


  % ----------------------------
  % Interpret final state / stage order
  % ----------------------------

  % final_state_or_order can be a single value:
  %
  %   'exposed' or 'exposure' -> older burial, recent exposure
  %   'buried'  or 'burial'   -> older exposure, recent burial
  %
  % or a two-element order:
  %
  %   ["burial","exposure"]
  %   ["exposure","burial"]
  %
  [stage_order,final_state] = parse_stage_order(final_state_or_order);


  % ----------------------------
  % Round durations to the model interval
  % ----------------------------

  % The forward model uses a fixed interval length. Round input durations to
  % the nearest interval. If a positive duration would round to zero, keep
  % one interval so that a requested exposure/burial state is not silently
  % removed.
  t_exposed_raw = t_exposed;
  t_buried_raw = t_buried;

  t_exposed = round(t_exposed ./ model_interval) .* model_interval;
  t_buried  = round(t_buried  ./ model_interval) .* model_interval;

  if t_exposed_raw > 0 && t_exposed == 0
      t_exposed = model_interval;
  end

  if t_buried_raw > 0 && t_buried == 0
      t_buried = model_interval;
  end

  if (t_exposed + t_buried) <= 0
      error('Rounded exposure/burial durations sum to zero. Reduce model_interval or increase durations.');
  end

  % Check that the final state has non-zero duration after rounding. This
  % avoids a mismatch between the requested collection state and the modelled
  % present-day state.
  if strcmp(final_state,'exposed') && t_exposed == 0
      error('final_state is exposed, but t_exposed is zero after rounding.');
  end

  if strcmp(final_state,'buried') && t_buried == 0
      error('final_state is buried, but t_buried is zero after rounding.');
  end


  % ----------------------------
  % Build full exposure/burial logical
  % ----------------------------

  n_exposed = round(t_exposed ./ model_interval);
  n_buried  = round(t_buried  ./ model_interval);

  interval_logical = logical([]);

  for ss = 1:numel(stage_order)

      if strcmp(stage_order(ss),'exposure')

          if n_exposed > 0
              interval_logical = [interval_logical, true(1,n_exposed)];
          end

      elseif strcmp(stage_order(ss),'burial')

          if n_buried > 0
              interval_logical = [interval_logical, false(1,n_buried)];
          end

      else
          error('stage_order can only contain exposure and burial.');
      end
  end

  if isempty(interval_logical)
      error('No exposure/burial intervals were created.');
  end

  EB_time = numel(interval_logical) .* model_interval;

  % Append full time and interval arrays. Time runs from oldest to present
  exposed_or_not.time = fliplr(0:model_interval:EB_time);

  % Full arrays contain time nodes. There are numel(time)-1 real intervals;
  % the final present-day node gets zero duration.
  present_logical = interval_logical(end);
  exposed_or_not.logical = logical([interval_logical, present_logical]);
  exposed_or_not.values = double(exposed_or_not.logical);
  exposed_or_not.interval_time = [model_interval .* ones(1,numel(interval_logical)), 0];


  % ----------------------------
  % Add scenario metadata
  % ----------------------------

  exposed_or_not.name = 'One-stage exposure/burial history';
  exposed_or_not.short_name = 'one_stage';
  exposed_or_not.unit = '';

  exposed_or_not.model_interval = model_interval;

  exposed_or_not.t_exposed_input = t_exposed_raw;
  exposed_or_not.t_buried_input = t_buried_raw;

  exposed_or_not.t_exposed = t_exposed;
  exposed_or_not.t_buried = t_buried;
  exposed_or_not.t_total = EB_time;

  exposed_or_not.final_state = final_state;
  exposed_or_not.stage_order = stage_order;


  % ----------------------------
  % Reduce exposure/burial history for faster computation
  % ----------------------------

  % The full logical contains a final present-day node. Reduced intervals
  % should be based only on real intervals, so use the interval_logical
  % vector created above.
  [reduced_logical,reduced_time,reduced_interval_time] = ...
      reduce_logical_history(interval_logical,exposed_or_not.time,model_interval);

  % Calculate cumulative exposure and burial times through the reduced
  % history. These fields are retained for diagnostics.
  t_expo = reduced_interval_time;
  t_expo(~reduced_logical) = 0;
  cum_t_expo = fliplr(cumsum(fliplr(t_expo)));

  t_bur = reduced_interval_time;
  t_bur(reduced_logical) = 0;
  cum_t_bur = fliplr(cumsum(fliplr(t_bur)));

  % Append a zero-duration present-day node to the reduced arrays. This
  % keeps plotting and downstream code consistent without adding artificial
  % production at the present.
  exposed_or_not.reduced_logical = logical([reduced_logical, present_logical]);
  exposed_or_not.reduced_time = [reduced_time, 0];
  exposed_or_not.reduced_values = double(exposed_or_not.reduced_logical);
  exposed_or_not.reduced_interval_time = [reduced_interval_time, 0];
  exposed_or_not.cum_t_expo = [cum_t_expo, 0];
  exposed_or_not.cum_t_bur = [cum_t_bur, 0];

  exposed_or_not.time_exposed = sum(t_expo);
  exposed_or_not.time_buried = sum(t_bur);


  % Get time of initial exposure, defined as the oldest non-zero-duration
  % exposure interval. If the model history contains no exposure, return 0.
  exposure_idx = find(exposed_or_not.reduced_logical & ...
                      exposed_or_not.reduced_interval_time > 0,1,'first');

  if ~isempty(exposure_idx)
      exposed_or_not.time_initial = exposed_or_not.reduced_time(exposure_idx);
  else
      exposed_or_not.time_initial = 0;
  end

end


%% Local helper functions

function [stage_order,final_state] = parse_stage_order(final_state_or_order)

  % Convert input to a string vector and standardise names
  if ischar(final_state_or_order)
      state_input = string({final_state_or_order});
  elseif iscellstr(final_state_or_order)
      state_input = string(final_state_or_order);
  elseif isstring(final_state_or_order)
      state_input = final_state_or_order;
  else
      error('final_state_or_order must be a character vector, string, or string/cell array.');
  end

  state_input = lower(strtrim(state_input));

  % Standardise synonyms
  for ii = 1:numel(state_input)

      if strcmp(state_input(ii),'exposed')
          state_input(ii) = 'exposure';
      elseif strcmp(state_input(ii),'buried')
          state_input(ii) = 'burial';
      end

      if ~strcmp(state_input(ii),'exposure') && ~strcmp(state_input(ii),'burial')
          error('States must be exposure/exposed or burial/buried.');
      end
  end

  if numel(state_input) == 1

      % Single input defines the present-day/final state
      if strcmp(state_input,'exposure')
          stage_order = ["burial","exposure"];
          final_state = 'exposed';
      else
          stage_order = ["exposure","burial"];
          final_state = 'buried';
      end

  elseif numel(state_input) == 2

      % Explicit chronological order from oldest to youngest/present
      if strcmp(state_input(1),state_input(2))
          error('A two-element stage_order must contain one exposure and one burial state.');
      end

      stage_order = state_input(:)';

      if strcmp(stage_order(end),'exposure')
          final_state = 'exposed';
      else
          final_state = 'buried';
      end

  else
      error('final_state_or_order must be a single final state or a two-element stage order.');
  end

end


function [reduced_logical,reduced_time,reduced_interval_time] = ...
    reduce_logical_history(interval_logical,time_nodes,model_interval)

  % Collapse consecutive exposure/burial states into longer intervals.
  % interval_logical has one value per real model interval; time_nodes has
  % one extra final present-day node.

  if isempty(interval_logical)
      reduced_logical = logical([]);
      reduced_time = [];
      reduced_interval_time = [];
      return
  end

  change_idx = [1, find(diff(interval_logical) ~= 0) + 1, numel(interval_logical) + 1];

  n_intervals = numel(change_idx) - 1;
  reduced_logical = false(1,n_intervals);
  reduced_time = zeros(1,n_intervals);
  reduced_interval_time = zeros(1,n_intervals);

  for ii = 1:n_intervals

      idx_start = change_idx(ii);
      idx_end = change_idx(ii+1) - 1;

      reduced_logical(ii) = interval_logical(idx_start);

      % Time at the start of this reduced interval. The time arrays are
      % ordered oldest to present, so this is the older boundary.
      reduced_time(ii) = time_nodes(idx_start);

      % Duration is the number of full model intervals represented
      reduced_interval_time(ii) = (idx_end - idx_start + 1) .* model_interval;

  end

end
