%
% ice_hist = linear_ice_surface_history(start_time_yr, thinning_rate_mka, ...
%     thinning_end_yr, initial_ice_surface_m, model_interval)
%
% ice_hist = linear_ice_surface_history(...,'final_ice_surface_m',0, ...
%     'sample_elevation_m',sample_elevation_m)
%
% Generates a simple linear ice-surface history for one-stage exposure/
% burial modelling. This is a reusable helper for cases where cover is not
% constant through time, but instead changes linearly as an ice surface
% thins towards the present.
%
% This function is deliberately separate from the core/transect modelling
% code so that the same ice-surface history can be used for:
%   - bedrock core/depth-profile samples;
%   - surface or erratic transects;
%   - future periods or time-series model variants that require a simple
%     imposed linear cover history.
%
% INPUTS
%
% start_time_yr
%   Oldest model time, in years before present.
%
% thinning_rate_mka
%   Linear thinning rate, in m/ka. This is a user-facing unit. The function
%   converts it internally to m/yr.
%
% thinning_end_yr
%   Time before present, in years, when thinning stops and the ice surface
%   reaches final_ice_surface_m. For younger times, the surface remains at
%   final_ice_surface_m.
%
% initial_ice_surface_m
%   Maximum/oldest ice-surface elevation, in m, relative to the same datum as
%   final_ice_surface_m and sample_elevation_m. The linear history is capped
%   at this value. If the specified thinning rate and start time are
%   insufficient to reach this value, the oldest modelled surface will be
%   lower than initial_ice_surface_m.
%
% model_interval
%   Model interval in years. Should usually be 10, 100 or 1000 to match the
%   main forward model.
%
% OPTIONAL NAME-VALUE INPUTS
%
% 'final_ice_surface_m'
%   Ice-surface elevation after thinning has ended. Default is 0 m.
%   For site-relative cover histories, use sample_elevation_m = 0 and set
%   final_ice_surface_m to the desired modern cover surface, if any.
%
% 'sample_elevation_m'
%   Optional sample elevation(s), in m, relative to the same datum as the ice
%   surface. If provided, the function also calculates cover depth:
%
%       cover_depth_m = max(0, ice_surface_m - sample_elevation_m)
%
%   A scalar elevation produces one cover history and an exposed_or_not
%   structure compatible with forward_model_ztCover_101426.m. A vector of
%   elevations produces one cover-depth row per sample, useful for transects.
%
% OUTPUT
%
% ice_hist is a structure containing:
%
%   time                         full time nodes, oldest to present, yr BP
%   interval_time                interval duration, with final 0 yr node
%   time_mid                     interval midpoints, yr BP
%   ice_surface_m                ice surface at time nodes
%   ice_surface_interval_m       ice surface at interval midpoints
%   cover_depth_m                optional cover depth at time nodes
%   cover_depth_interval_m       optional cover depth at interval midpoints
%   exposed_or_not               optional, for scalar sample_elevation_m
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function ice_hist = linear_ice_surface_history(start_time_yr, thinning_rate_mka, ...
    thinning_end_yr, initial_ice_surface_m, model_interval, varargin)


% Check required inputs
if nargin < 5
    error('linear_ice_surface_history requires at least five inputs.');
end

if isempty(start_time_yr) || start_time_yr <= 0
    error('start_time_yr must be positive.');
end

if isempty(thinning_rate_mka) || thinning_rate_mka <= 0
    error('thinning_rate_mka must be positive and in m/ka.');
end

if isempty(thinning_end_yr) || thinning_end_yr < 0
    error('thinning_end_yr must be zero or positive.');
end

if isempty(model_interval) || model_interval <= 0
    error('model_interval must be positive.');
end

if isempty(initial_ice_surface_m)
    error('initial_ice_surface_m must be provided.');
end


% Parse optional inputs
p = inputParser;
p.FunctionName = 'linear_ice_surface_history';

addParameter(p,'final_ice_surface_m',0,@(x) isnumeric(x) && isscalar(x));
addParameter(p,'sample_elevation_m',[],@(x) isempty(x) || isnumeric(x));
addParameter(p,'cap_at_initial',true,@(x) islogical(x) || isnumeric(x));

parse(p,varargin{:});

final_ice_surface_m = p.Results.final_ice_surface_m;
sample_elevation_m = p.Results.sample_elevation_m;
cap_at_initial = logical(p.Results.cap_at_initial);


% Initial surface should normally be equal to or higher than the final
% surface for a thinning history.
if cap_at_initial && initial_ice_surface_m < final_ice_surface_m
    error('initial_ice_surface_m must be >= final_ice_surface_m for a thinning history.');
end


% Round model times to the requested model interval
start_time_yr_rounded = round(start_time_yr ./ model_interval) .* model_interval;
thinning_end_yr_rounded = round(thinning_end_yr ./ model_interval) .* model_interval;

if start_time_yr_rounded <= 0
    start_time_yr_rounded = model_interval;
end

if thinning_end_yr_rounded > start_time_yr_rounded
    error('thinning_end_yr must be younger than or equal to start_time_yr.');
end


% Time vector. The main model convention is oldest to present
time = fliplr(0:model_interval:start_time_yr_rounded);
interval_time = [abs(diff(time)), 0];

% Interval midpoints are used for interval-based cover depths, because the
% forward model treats cover as approximately constant within each interval.
time_mid = time(1:end-1) - interval_time(1:end-1)./2;


% Convert thinning rate from m/ka to m/yr.
thinning_rate_myr = thinning_rate_mka ./ 1000;


% Calculate ice-surface elevation at time nodes and interval midpoints.
ice_surface_m = calc_surface(time, thinning_rate_myr, thinning_end_yr_rounded, ...
    final_ice_surface_m, initial_ice_surface_m, cap_at_initial);

ice_surface_interval_m = calc_surface(time_mid, thinning_rate_myr, thinning_end_yr_rounded, ...
    final_ice_surface_m, initial_ice_surface_m, cap_at_initial);


% Store core output
ice_hist = struct();

ice_hist.time = time;
ice_hist.interval_time = interval_time;
ice_hist.time_mid = time_mid;

ice_hist.ice_surface_m = ice_surface_m;
ice_hist.ice_surface_interval_m = ice_surface_interval_m;

ice_hist.start_time_yr = start_time_yr;
ice_hist.start_time_yr_rounded = start_time_yr_rounded;
ice_hist.thinning_end_yr = thinning_end_yr;
ice_hist.thinning_end_yr_rounded = thinning_end_yr_rounded;
ice_hist.thinning_rate_mka = thinning_rate_mka;
ice_hist.thinning_rate_myr = thinning_rate_myr;
ice_hist.initial_ice_surface_m = initial_ice_surface_m;
ice_hist.final_ice_surface_m = final_ice_surface_m;
ice_hist.model_interval = model_interval;

ice_hist.initial_cap_reached = any(ice_surface_m >= initial_ice_surface_m);


% If sample elevation(s) are provided, calculate cover depth and exposure
% state. Use the shared converter so scalar core sites and vector transects
% return the same cover/exposure fields as the other IceSurface generators.
if ~isempty(sample_elevation_m)

    if exist('ice_surface_to_sample_cover','file') == 2

        cover_history = ice_surface_to_sample_cover(ice_hist,sample_elevation_m);

        ice_hist.sample_elevation_m = cover_history.sample_elevation_m;
        ice_hist.cover_depth_m = cover_history.cover_depth_m;
        ice_hist.cover_depth_cm = cover_history.cover_depth_cm;
        ice_hist.cover_depth_interval_m = cover_history.cover_depth_interval_m;
        ice_hist.cover_depth_interval_cm = cover_history.cover_depth_interval_cm;
        ice_hist.exposure_interval_logical = cover_history.exposure_interval_logical;
        ice_hist.exposed_or_not = cover_history.exposed_or_not;

        if isfield(cover_history,'exposed_or_not_single')
            ice_hist.exposed_or_not_single = cover_history.exposed_or_not_single;
        end
        if isfield(cover_history,'time_exposed')
            ice_hist.time_exposed = cover_history.time_exposed;
        end
        if isfield(cover_history,'time_buried')
            ice_hist.time_buried = cover_history.time_buried;
        end

    else

        % Fallback retained for unusual path states where the shared helper is
        % unavailable. This preserves the original scalar behaviour, but
        % vector transects require ice_surface_to_sample_cover.m.
        sample_elevation_m = sample_elevation_m(:);

        cover_depth_m = max(bsxfun(@minus, ice_surface_m, sample_elevation_m), 0);
        cover_depth_interval_m = max(bsxfun(@minus, ice_surface_interval_m, sample_elevation_m), 0);

        ice_hist.sample_elevation_m = sample_elevation_m;
        ice_hist.cover_depth_m = cover_depth_m;
        ice_hist.cover_depth_cm = cover_depth_m .* 100;
        ice_hist.cover_depth_interval_m = cover_depth_interval_m;
        ice_hist.cover_depth_interval_cm = cover_depth_interval_m .* 100;
        ice_hist.exposure_interval_logical = cover_depth_interval_m <= 0;

        if numel(sample_elevation_m) == 1

            interval_logical = ice_hist.exposure_interval_logical;
            full_logical = [interval_logical, interval_logical(end)];

            ice_hist.exposed_or_not = build_exposure_struct( ...
                time, interval_time, full_logical, model_interval);

        else

            error(['Vector sample_elevation_m requires ice_surface_to_sample_cover.m ', ...
                'so per-sample exposed_or_not histories can be generated.']);

        end

    end

end

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%% Local functions %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function surface_m = calc_surface(time_yr, thinning_rate_myr, thinning_end_yr, ...
    final_surface_m, initial_surface_m, cap_at_initial)

    % For times younger than thinning_end_yr, the surface has reached its
    % final elevation. For older times, back-calculate a linear increase in
    % ice-surface elevation.
    surface_m = final_surface_m + max(0, time_yr - thinning_end_yr) .* thinning_rate_myr;

    % Cap the oldest/highest surface at the specified initial ice surface.
    if cap_at_initial
        surface_m(surface_m > initial_surface_m) = initial_surface_m;
    end

end


function exposed_or_not = build_exposure_struct(time, interval_time, full_logical, model_interval)

    % Build an exposed_or_not structure from a full interval logical.
    % This mirrors the output convention used by time_series_logical.m and
    % one_stage_logical.m.

    interval_logical = logical(full_logical(1:end-1));
    interval_duration = interval_time(1:end-1);

    if isempty(interval_logical)
        error('Exposure logical contains no real intervals.');
    end

    % Identify runs of consecutive exposure/burial states.
    run_start = [1, find(diff(interval_logical) ~= 0) + 1];
    run_end = [run_start(2:end)-1, numel(interval_logical)];

    reduced_logical = false(1,numel(run_start));
    reduced_time = zeros(1,numel(run_start));
    reduced_interval_time = zeros(1,numel(run_start));

    for r = 1:numel(run_start)
        idx = run_start(r):run_end(r);
        reduced_logical(r) = interval_logical(run_start(r));
        reduced_time(r) = time(run_start(r));
        reduced_interval_time(r) = sum(interval_duration(idx));
    end

    % Append final present-day node with zero duration.
    reduced_logical = [reduced_logical, reduced_logical(end)];
    reduced_time = [reduced_time, 0];
    reduced_interval_time = [reduced_interval_time, 0];

    % Cumulative exposure and burial times for diagnostics
    t_expo = reduced_interval_time(1:end-1) .* reduced_logical(1:end-1);
    t_bur = reduced_interval_time(1:end-1) .* ~reduced_logical(1:end-1);

    cum_t_expo = [fliplr(cumsum(fliplr(t_expo))), 0];
    cum_t_bur = [fliplr(cumsum(fliplr(t_bur))), 0];

    exposed_or_not = struct();

    exposed_or_not.logical = logical(full_logical);
    exposed_or_not.time = time;
    exposed_or_not.interval_time = interval_time;

    exposed_or_not.reduced_logical = reduced_logical;
    exposed_or_not.reduced_time = reduced_time;
    exposed_or_not.reduced_interval_time = reduced_interval_time;

    exposed_or_not.cum_t_expo = cum_t_expo;
    exposed_or_not.cum_t_bur = cum_t_bur;

    exposed_or_not.time_exposed = sum(interval_duration(interval_logical));
    exposed_or_not.time_buried = sum(interval_duration(~interval_logical));

    exposed_or_not.model_interval = model_interval;
    exposed_or_not.generator = 'linear_ice_surface_history';

end
