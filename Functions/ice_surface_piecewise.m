%
% ice_history = ice_surface_piecewise(stages,model_interval)
%
% Generates a flexible piecewise-linear ice-surface history from user-defined
% stages.
%
% IMPORTANT STAGE ORDER
%
% Stages are defined from YOUNGEST TO OLDEST, because this is usually how
% ice-surface scenarios are conceptualised from the present:
%
%   stage 1 = most recent stage, adjacent to collection / present day
%   stage 2 = next older stage
%   ...
%   stage n = oldest stage
%
% The output history is still returned in the model-standard direction:
%   oldest time  -->  present
%
% so that it is compatible with forward_model_ztCover_101426.m and the other
% exposure-history generators.
%
% EXAMPLE
%
% stages(1).type = 'thinning';       % youngest stage: thinning to present
% stages(1).duration_ka = 5;
% stages(1).rate_mka = 20;
%
% stages(2).type = 'thickening';     % older rethickening
% stages(2).duration_ka = 3;
% stages(2).rate_mka = 30;
%
% stages(3).type = 'constant';       % oldest stable/covered interval
% stages(3).duration_ka = 20;
%
% ice_history = ice_surface_piecewise(stages,1000, ...
%     'present_ice_surface_m',0, ...
%     'min_ice_surface_m',0);
%
% STAGE TYPES
%
% 'thinning'
%   Ice surface lowered from older to younger time. Moving backwards from
%   present, the ice surface increases by rate * duration.
%
% 'thickening'
%   Ice surface rose from older to younger time. Moving backwards from
%   present, the ice surface decreases by rate * duration.
%
% 'constant', 'stable', 'hold', 'pause'
%   Ice surface is constant through the stage.
%
% Each stage requires a duration and, for thinning/thickening, either:
%
%   rate_mka    surface-change rate, m/ka
% or
%   delta_m     absolute surface change across the stage, m
%
% OUTPUT
%
% ice_history contains:
%
%   time                         time nodes, oldest to present, yr BP
%   interval_time                interval durations, final value 0
%   time_mid                     interval midpoints, yr BP
%   ice_surface_m                ice surface at time nodes, m
%   ice_surface_interval_m       ice surface at interval midpoints, m
%   stages_youngest_to_oldest    original stage definitions
%   stage_table                  resolved stage durations and boundaries
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function ice_history = ice_surface_piecewise(stages,model_interval,varargin)

% Check inputs
if nargin < 2
    error('ice_surface_piecewise requires stages and model_interval.');
end

if isempty(stages) || ~isstruct(stages)
    error('stages must be a non-empty structure array.');
end

if isempty(model_interval) || model_interval <= 0
    error('model_interval must be positive.');
end


% Parse optional inputs
p = inputParser;
p.FunctionName = 'ice_surface_piecewise';

addParameter(p,'present_ice_surface_m',0,@(x) isnumeric(x) && isscalar(x));
addParameter(p,'start_time_yr',[],@(x) isempty(x) || (isnumeric(x) && isscalar(x) && x > 0));
addParameter(p,'min_ice_surface_m',-Inf,@(x) isnumeric(x) && isscalar(x));
addParameter(p,'max_ice_surface_m',Inf,@(x) isnumeric(x) && isscalar(x));
addParameter(p,'scenario_idx',1,@(x) isnumeric(x) && isscalar(x) && x >= 1);
addParameter(p,'sample_elevation_m',[],@(x) isempty(x) || isnumeric(x));
addParameter(p,'name','Piecewise ice-surface history',@(x) ischar(x) || isstring(x));
addParameter(p,'short_name','Piecewise',@(x) ischar(x) || isstring(x));
addParameter(p,'duration_policy','truncate_oldest',@(x) ischar(x) || isstring(x));

parse(p,varargin{:});

present_ice_surface_m = p.Results.present_ice_surface_m;
start_time_yr = p.Results.start_time_yr;
min_ice_surface_m = p.Results.min_ice_surface_m;
max_ice_surface_m = p.Results.max_ice_surface_m;
scenario_idx = p.Results.scenario_idx;
sample_elevation_m = p.Results.sample_elevation_m;
history_name = char(p.Results.name);
short_name = char(p.Results.short_name);
duration_policy = lower(strtrim(char(p.Results.duration_policy)));


if min_ice_surface_m > max_ice_surface_m
    error('min_ice_surface_m must be <= max_ice_surface_m.');
end


% Resolve stage durations and surface changes. Stages are supplied youngest
% to oldest, so the first boundary is the present day.
n_stages = numel(stages);

stage_duration_yr = zeros(1,n_stages);
stage_delta_m_backward = zeros(1,n_stages);
stage_type = cell(1,n_stages);

for s = 1:n_stages

    this_stage = stages(s);

    if ~isfield(this_stage,'type') || isempty(this_stage.type)
        error('Each stage must include a type field.');
    end

    stage_type{s} = lower(char(this_stage.type));

    stage_duration_yr(s) = get_stage_duration_yr(this_stage,scenario_idx);

    if stage_duration_yr(s) < 0
        error('Stage durations must be zero or positive.');
    end

    stage_delta_m_backward(s) = get_stage_delta_m_backward(this_stage,stage_type{s},scenario_idx);

end


% Resolve the requested model start time and align it to the model interval.
% Stages are supplied youngest-to-oldest. If independently sampled stage
% durations exceed the sampled start time, the default behaviour is to
% preserve the youngest stages and trim the oldest stage(s). This avoids
% Monte Carlo runs failing simply because one sampled scenario has an
% over-long oldest/background stage. Users who prefer strict rejection can
% set duration_policy = 'error'.
total_stage_time_yr_raw = sum(stage_duration_yr);

if isempty(start_time_yr)
    start_time_yr = total_stage_time_yr_raw;
end

start_time_yr_rounded = round(start_time_yr ./ model_interval) .* model_interval;

if start_time_yr_rounded <= 0
    start_time_yr_rounded = model_interval;
end

duration_adjustment = 'none';

if total_stage_time_yr_raw > start_time_yr_rounded + eps

    switch duration_policy

        case {'truncate_oldest','trim_oldest','clip_oldest'}

            [stage_duration_yr,stage_delta_m_backward,stage_type] = ...
                truncate_oldest_stages(stage_duration_yr,stage_delta_m_backward,stage_type,start_time_yr_rounded);

            duration_adjustment = 'oldest stages truncated to fit rounded start_time_yr';

        case {'error','strict','reject'}

            error(['start_time_yr is younger than the total duration of the stage list. ' ...
                   'Increase start_time_bnds, reduce stage duration bounds, or set duration_policy to ''truncate_oldest''.']);

        otherwise

            error('Unsupported duration_policy "%s".',duration_policy);

    end

end

% Remove zero-duration stages. Zero-duration stages create duplicate
% boundary times, which are not suitable for interp1.
active_stages = stage_duration_yr > eps;
stage_duration_yr = stage_duration_yr(active_stages);
stage_delta_m_backward = stage_delta_m_backward(active_stages);
stage_type = stage_type(active_stages);

if isempty(stage_duration_yr)
    error('No positive-duration stages remain after applying duration_policy.');
end

n_stages = numel(stage_duration_yr);
total_stage_time_yr = sum(stage_duration_yr);


% Boundary times and ice-surface elevations, moving from present backwards
boundary_time_yr = [0, cumsum(stage_duration_yr)];
boundary_surface_m = zeros(1,n_stages+1);
boundary_surface_m(1) = present_ice_surface_m;

for s = 1:n_stages

    boundary_surface_m(s+1) = boundary_surface_m(s) + stage_delta_m_backward(s);

    % Apply optional caps at stage boundaries. This is useful if a sampled
    % thickening/thinning sequence would otherwise create physically
    % impossible values.
    boundary_surface_m(s+1) = min(max(boundary_surface_m(s+1),min_ice_surface_m),max_ice_surface_m);

end


% If the rounded model duration is longer than the active stage list, extend
% the oldest boundary as a constant ice surface. This represents an older
% background interval before the user-defined multistage event.
if start_time_yr_rounded > boundary_time_yr(end) + eps
    boundary_time_yr = [boundary_time_yr, start_time_yr_rounded];
    boundary_surface_m = [boundary_surface_m, boundary_surface_m(end)];
    stage_type{end+1} = 'constant_extension';
    stage_duration_yr(end+1) = start_time_yr_rounded - total_stage_time_yr;
    stage_delta_m_backward(end+1) = 0;
    duration_adjustment = append_adjustment(duration_adjustment,'oldest constant extension added to reach rounded start_time_yr');
end


% Time vector in model-standard direction: oldest to present
time = fliplr(0:model_interval:start_time_yr_rounded);
interval_time = [abs(diff(time)), 0];
time_mid = time(1:end-1) - interval_time(1:end-1)./2;


% Interpolate the piecewise ice-surface history to model time nodes and
% interval midpoints. Boundary times are increasing from present to oldest.
ice_surface_m = interp1(boundary_time_yr,boundary_surface_m,time,'linear');
ice_surface_interval_m = interp1(boundary_time_yr,boundary_surface_m,time_mid,'linear');

% Protect against tiny interpolation excursions beyond caps
ice_surface_m = min(max(ice_surface_m,min_ice_surface_m),max_ice_surface_m);
ice_surface_interval_m = min(max(ice_surface_interval_m,min_ice_surface_m),max_ice_surface_m);


% Store output
ice_history = struct();

ice_history.time = time;
ice_history.interval_time = interval_time;
ice_history.time_mid = time_mid;

ice_history.ice_surface_m = ice_surface_m;
ice_history.ice_surface_interval_m = ice_surface_interval_m;

ice_history.mode = 'multistage_piecewise';
ice_history.name = history_name;
ice_history.short_name = short_name;

ice_history.present_ice_surface_m = present_ice_surface_m;
ice_history.start_time_yr = start_time_yr;
ice_history.start_time_yr_rounded = start_time_yr_rounded;
ice_history.model_interval = model_interval;
ice_history.duration_policy = duration_policy;
ice_history.duration_adjustment = duration_adjustment;

ice_history.min_ice_surface_m = min_ice_surface_m;
ice_history.max_ice_surface_m = max_ice_surface_m;

ice_history.stages_youngest_to_oldest = stages;
ice_history.stage_type = stage_type;
ice_history.stage_duration_yr = stage_duration_yr;
ice_history.stage_delta_m_backward = stage_delta_m_backward;
ice_history.boundary_time_yr = boundary_time_yr;
ice_history.boundary_surface_m = boundary_surface_m;

ice_history.stage_table = table( ...
    stage_type(:), ...
    stage_duration_yr(:), ...
    stage_delta_m_backward(:), ...
    'VariableNames',{'type','duration_yr','delta_m_backward'});


% Optional sample cover conversion
if ~isempty(sample_elevation_m)

    cover_history = ice_surface_to_sample_cover(ice_history,sample_elevation_m);

    ice_history.sample_elevation_m = cover_history.sample_elevation_m;
    ice_history.cover_depth_m = cover_history.cover_depth_m;
    ice_history.cover_depth_cm = cover_history.cover_depth_cm;
    ice_history.cover_depth_interval_m = cover_history.cover_depth_interval_m;
    ice_history.cover_depth_interval_cm = cover_history.cover_depth_interval_cm;
    ice_history.exposure_interval_logical = cover_history.exposure_interval_logical;
    ice_history.exposed_or_not = cover_history.exposed_or_not;

end

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%% Local functions %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [stage_duration_yr,stage_delta_m_backward,stage_type] = truncate_oldest_stages(stage_duration_yr,stage_delta_m_backward,stage_type,target_duration_yr)

    % Preserve the youngest stages first and trim from the oldest end of the
    % stage list. If a stage is partially retained, its surface change is
    % scaled in proportion to the retained duration. This keeps rate-based
    % stages internally consistent and gives a reasonable approximation for
    % delta-based stages.

    remaining_yr = target_duration_yr;

    new_duration = zeros(size(stage_duration_yr));
    new_delta = zeros(size(stage_delta_m_backward));

    for s = 1:numel(stage_duration_yr)

        if remaining_yr <= eps
            break
        end

        keep_duration = min(stage_duration_yr(s),remaining_yr);
        new_duration(s) = keep_duration;

        if stage_duration_yr(s) > 0
            keep_fraction = keep_duration ./ stage_duration_yr(s);
        else
            keep_fraction = 0;
        end

        new_delta(s) = stage_delta_m_backward(s) .* keep_fraction;
        remaining_yr = remaining_yr - keep_duration;

    end

    stage_duration_yr = new_duration;
    stage_delta_m_backward = new_delta;

end


function adjustment = append_adjustment(adjustment,new_text)

    if strcmpi(adjustment,'none')
        adjustment = new_text;
    else
        adjustment = [adjustment '; ' new_text];
    end

end


function duration_yr = get_stage_duration_yr(stage,scenario_idx)

    % Duration can be supplied in years or ka. For MC wrappers, scenario-
    % specific arrays are supported by using rand_duration_ka or
    % rand_duration_yr.

    if isfield(stage,'rand_duration_yr')
        duration_yr = pick_value(stage.rand_duration_yr,scenario_idx);
    elseif isfield(stage,'duration_yr')
        duration_yr = pick_value(stage.duration_yr,scenario_idx);
    elseif isfield(stage,'rand_duration_ka')
        duration_yr = pick_value(stage.rand_duration_ka,scenario_idx) .* 1000;
    elseif isfield(stage,'duration_ka')
        duration_yr = pick_value(stage.duration_ka,scenario_idx) .* 1000;
    elseif isfield(stage,'duration_bnds_ka')
        % This function is not intended to do MC sampling. For a deterministic
        % diagnostic call, use the midpoint of bounds.
        duration_yr = mean(stage.duration_bnds_ka) .* 1000;
        warning('Using midpoint of duration_bnds_ka for stage duration. MC wrappers should sample durations before calling this function.');
    elseif isfield(stage,'duration_bnds')
        duration_yr = mean(stage.duration_bnds) .* 1000;
        warning('Using midpoint of duration_bnds for stage duration, assuming ka. MC wrappers should sample durations before calling this function.');
    else
        error('Each stage must specify duration_yr, duration_ka, or sampled duration fields.');
    end

end


function delta_m_backward = get_stage_delta_m_backward(stage,stage_type,scenario_idx)

    % delta_m_backward is the ice-surface change when moving backwards from
    % the younger boundary to the older boundary of the stage.
    %
    % For a thinning stage, older ice is higher than younger ice, so the
    % backwards delta is positive. For a thickening stage, older ice is lower
    % than younger ice, so the backwards delta is negative.

    switch stage_type

        case {'constant','stable','hold','pause','exposure','burial'}
            delta_m_backward = 0;

        case {'thinning','thin','lowering'}
            delta_abs = get_stage_delta_abs(stage,scenario_idx);
            delta_m_backward = abs(delta_abs);

        case {'thickening','thicken','raising','rethickening'}
            delta_abs = get_stage_delta_abs(stage,scenario_idx);
            delta_m_backward = -abs(delta_abs);

        otherwise
            error('Unsupported stage type "%s".',stage_type);

    end

end


function delta_abs = get_stage_delta_abs(stage,scenario_idx)

    if isfield(stage,'rand_delta_m')
        delta_abs = pick_value(stage.rand_delta_m,scenario_idx);
    elseif isfield(stage,'delta_m')
        delta_abs = pick_value(stage.delta_m,scenario_idx);
    elseif isfield(stage,'rand_rate_mka')
        rate_mka = pick_value(stage.rand_rate_mka,scenario_idx);
        duration_yr = get_stage_duration_yr(stage,scenario_idx);
        delta_abs = rate_mka .* duration_yr ./ 1000;
    elseif isfield(stage,'rate_mka')
        rate_mka = pick_value(stage.rate_mka,scenario_idx);
        duration_yr = get_stage_duration_yr(stage,scenario_idx);
        delta_abs = rate_mka .* duration_yr ./ 1000;
    elseif isfield(stage,'rate_bnds_mka')
        rate_mka = mean(stage.rate_bnds_mka);
        duration_yr = get_stage_duration_yr(stage,scenario_idx);
        delta_abs = rate_mka .* duration_yr ./ 1000;
        warning('Using midpoint of rate_bnds_mka for stage rate. MC wrappers should sample rates before calling this function.');
    elseif isfield(stage,'rate_bnds')
        rate_mka = mean(stage.rate_bnds);
        duration_yr = get_stage_duration_yr(stage,scenario_idx);
        delta_abs = rate_mka .* duration_yr ./ 1000;
        warning('Using midpoint of rate_bnds for stage rate, assuming m/ka. MC wrappers should sample rates before calling this function.');
    else
        error('Thinning/thickening stages require rate_mka, delta_m, or sampled equivalents.');
    end

end


function value = pick_value(x,scenario_idx)

    if isempty(x)
        error('Empty stage parameter value.');
    end

    if isscalar(x)
        value = x;
    else
        x = x(:);
        if scenario_idx > numel(x)
            error('scenario_idx exceeds length of stage parameter array.');
        end
        value = x(scenario_idx);
    end

end
