%
% exposed_or_not = time_series_logical(time_series,threshold_frac,t_start,data_use)
% exposed_or_not = time_series_logical(time_series,threshold_frac,t_start,data_use,model_interval,frac_buried)
%
% Creates a logical record of time intervals that are either exposed or
% buried based on time-series data and a threshold:
%
%   1 = exposed
%   0 = buried
%
% Output is used by the core time-series model to forward model cosmogenic
% nuclide concentrations through time.
%
% time_series is a structure with:
%
%   time_series.data(:,1) = time in years before present
%   time_series.data(:,2) = corresponding time-series value
%
% time_series can also contain:
%
%   time_series.name
%   time_series.short_name
%   time_series.unit
%
% threshold_frac is a fraction of the data range (0-1), not a fraction of
% the maximum value alone. The threshold value is calculated as:
%
%   min(value) + threshold_frac * (max(value) - min(value))
%
% t_start is the total model time in years before present. User-facing
% scripts should usually accept start-time bounds in ka, then convert to
% years before calling this function.
%
% data_use controls how the time-series value is converted to exposure or
% burial:
%
%   'normal'   : values above the threshold are exposed
%   'opposite' : values below the threshold are exposed
%
% model_interval is the time step for the full-resolution exposure/burial
% history, in years. It must be 10, 100 or 1000 years, consistent with the
% reference model.
%
% frac_buried is an optional fraction of each exposure period that is moved
% into the following burial period.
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
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function exposed_or_not = time_series_logical(time_series,threshold_frac,t_start,data_use,model_interval,frac_buried)

  % ----------------------------
  % Check required inputs
  % ----------------------------
  if (nargin < 3 || nargin > 6)
      error('time_series_logical has wrong number of inputs!');
  end

  if ~isstruct(time_series) || ~isfield(time_series,'data')
      error('time_series must be a structure containing the field time_series.data.');
  end

  if size(time_series.data,2) ~= 2
      error('time_series.data requires two columns: time in years BP and values.');
  end

  if ~isscalar(threshold_frac) || isnan(threshold_frac)
      error('threshold_frac must be a scalar value between 0 and 1.');
  end

  if (threshold_frac < 0 || threshold_frac > 1)
      error('threshold_frac must be between 0 and 1!');
  end

  if ~isscalar(t_start) || isnan(t_start) || t_start <= 0
      error('t_start must be a positive scalar in years before present.');
  end

  % If data_use is not specified, use the original default behaviour
  if (nargin < 4) || isempty(data_use)
      data_use = 'normal';
  end

  data_use = lower(strtrim(char(data_use)));

  if strcmp(data_use,'normal')
      opposite = false;
  elseif strcmp(data_use,'opposite')
      opposite = true;
  else
      error('data_use should be "normal" or "opposite"!');
  end

  % If model time interval is not specified, use the reference-model default
  if (nargin < 5) || isempty(model_interval)
      model_interval = 1000;
  end

  if (model_interval ~= 1000 && model_interval ~= 100 && model_interval ~= 10)
      error('model_interval must be 10, 100 or 1000 years!');
  end

  if (nargin < 6) || isempty(frac_buried)
      frac_buried = 0;
  end

  if ~isscalar(frac_buried) || isnan(frac_buried) || frac_buried < 0 || frac_buried > 1
      error('frac_buried must be a scalar fraction between 0 and 1.');
  end


  % ----------------------------
  % Clean and standardise the time series
  % ----------------------------

  ts_data = double(time_series.data);

  % Remove rows with missing time or values
  valid_rows = all(~isnan(ts_data),2);
  ts_data = ts_data(valid_rows,:);

  if size(ts_data,1) < 2
      error('time_series.data must contain at least two non-NaN rows.');
  end

  % Sort from present to past if needed
  [~,sort_idx] = sort(ts_data(:,1),'ascend');
  ts_data = ts_data(sort_idx,:);

  % Remove duplicate time points. If duplicates exist, the first value is retained.
  [ts_time,unique_idx] = unique(ts_data(:,1),'stable');
  ts_value = ts_data(unique_idx,2);

  if any(diff(ts_time) <= 0)
      error('time_series.data time column must be strictly increasing after removing duplicates.');
  end

  % Some driver files, may begin slightly before present day (e.g. 100 yr 
  % BP). The model time grid starts at 0 yr BP, so prepend a present-day 
  % value equal to the youngest available value.
  if ts_time(1) > 0
      ts_time = [0; ts_time(:)];
      ts_value = [ts_value(1); ts_value(:)];
  else
      ts_time = ts_time(:);
      ts_value = ts_value(:);
  end

  % Prevent silent extrapolation beyond the driver time series
  if t_start > ts_time(end)
      error(['t_start is older than the available time-series data. ', ...
             'Reduce the model start time or provide a longer time series.']);
  end


  % ----------------------------
  % Build the full model-interval time series
  % ----------------------------

  % Round the model start time to the nearest model interval. This avoids 
  % very short artificial intervals at the start of the model run.
  t_start_a = round(t_start ./ model_interval) .* model_interval;

  if t_start_a <= 0
      error('Rounded t_start is zero. Increase t_start or reduce model_interval.');
  end

  if t_start_a > ts_time(end)
      % Rounding can occasionally push t_start slightly beyond the driver
      % record. Step back by one model interval rather than extrapolating.
      t_start_a = floor(t_start ./ model_interval) .* model_interval;
  end

  % Create time nodes from present to past, interpolate, then flip so that
  % all model arrays run from oldest to present.
  time_present_to_past = 0:model_interval:t_start_a;
  values_present_to_past = interp1(ts_time,ts_value,time_present_to_past,'linear');

  % Fill any unexpected NaNs conservatively using the nearest valid value.
  % This should rarely be needed after the checks above, but protects
  % against unusual input files.
  values_present_to_past = fill_nan_nearest(values_present_to_past);

  % Compute threshold value from the full driver-data range, not just the
  % interpolated section used in this particular model run.
  threshold = min(ts_value) + ((max(ts_value)-min(ts_value)) .* threshold_frac);

  % Determine intervals of exposure and burial using threshold and create
  % logical. Default: values above threshold = exposure.
  if opposite
      logical_present_to_past = values_present_to_past < threshold;
  else
      logical_present_to_past = values_present_to_past > threshold;
  end

  % Flip data so that oldest time is first.
  exposed_or_not.time = fliplr(time_present_to_past);
  exposed_or_not.values = fliplr(values_present_to_past);
  exposed_or_not.logical = logical(fliplr(logical_present_to_past));

  % Full arrays contain time nodes. There are numel(time)-1 real intervals;
  % the final present-day node gets zero duration.
  exposed_or_not.interval_time = [model_interval .* ones(1,numel(exposed_or_not.time)-1), 0];


  % ----------------------------
  % Add time-series metadata to output
  % ----------------------------

  if isfield(time_series,'name') && ~isempty(time_series.name)
      exposed_or_not.name = time_series.name;
  else
      exposed_or_not.name = 'Time series';
  end

  if isfield(time_series,'short_name') && ~isempty(time_series.short_name)
      exposed_or_not.short_name = time_series.short_name;
  else
      exposed_or_not.short_name = exposed_or_not.name;
  end

  if isfield(time_series,'unit') && ~isempty(time_series.unit)
      exposed_or_not.unit = time_series.unit;
  else
      exposed_or_not.unit = '';
  end

  exposed_or_not.threshold = threshold;
  exposed_or_not.threshold_frac = threshold_frac;
  exposed_or_not.data_use = data_use;
  exposed_or_not.model_interval = model_interval;
  exposed_or_not.t_start = t_start;
  exposed_or_not.t_start_rounded = t_start_a;
  exposed_or_not.frac_buried = frac_buried;


  % ----------------------------
  % Reduce exposure/burial history for faster computation
  % ----------------------------

  % The full logical contains a final present-day node. Reduced intervals
  % should be based only on real intervals, so use 1:end-1.
  interval_logical = exposed_or_not.logical(1:end-1);

  [reduced_logical,reduced_time,reduced_interval_time] = ...
      reduce_logical_history(interval_logical,exposed_or_not.time,model_interval);


  % Optionally move a fraction of each exposure interval into the following
  % burial interval
  if frac_buried > 0 && ~isempty(reduced_logical)

      for ii = 1:numel(reduced_interval_time)

          if reduced_logical(ii)

              % Only adjust exposure intervals that are followed by another
              % interval. If the final interval is exposure, shortening it
              % would otherwise reduce the total model duration.
              if ii < numel(reduced_interval_time)

                  exp_time_buried = round(reduced_interval_time(ii) .* frac_buried);

                  % Do not let the exposure interval become negative
                  exp_time_buried = min(exp_time_buried,reduced_interval_time(ii));

                  reduced_interval_time(ii) = reduced_interval_time(ii) - exp_time_buried;

                  % Consecutive reduced intervals alternate exposure/burial,
                  % so the following interval receives the transferred time.
                  reduced_interval_time(ii+1) = reduced_interval_time(ii+1) + exp_time_buried;

                  % Move the start of the following burial period younger by
                  % the amount of exposure time reassigned to burial
                  reduced_time(ii+1) = reduced_time(ii+1) + exp_time_buried;

              end
          end
      end
  end


  % Calculate cumulative exposure and burial times through the reduced history
  t_expo = reduced_interval_time;
  t_expo(~reduced_logical) = 0;
  cum_t_expo = fliplr(cumsum(fliplr(t_expo)));

  t_bur = reduced_interval_time;
  t_bur(reduced_logical) = 0;
  cum_t_bur = fliplr(cumsum(fliplr(t_bur)));

  % Append a zero-duration present-day node to the reduced arrays
  present_logical = exposed_or_not.logical(end);

  exposed_or_not.reduced_logical = logical([reduced_logical, present_logical]);
  exposed_or_not.reduced_time = [reduced_time, 0];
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

function values = fill_nan_nearest(values)

  % Fill NaNs using the closest valid value. First sweep from present to
  % past, then from past to present to fill any leading NaNs.

  if ~any(isnan(values))
      return
  end

  for ii = 2:numel(values)
      if isnan(values(ii))
          values(ii) = values(ii-1);
      end
  end

  for ii = numel(values)-1:-1:1
      if isnan(values(ii))
          values(ii) = values(ii+1);
      end
  end

  if any(isnan(values))
      error('Unable to interpolate time-series values onto model time grid.');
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
