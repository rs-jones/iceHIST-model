%
% cover_history = ice_surface_to_sample_cover(ice_history,sample_elevation_m)
%
% Converts an ice-surface history into sample-specific cover-depth and
% exposure/burial histories.
%
% This helper is shared by IceSurface-style model versions.
% It keeps the physical ice-surface generator separate from the cosmogenic
% forward model. The same ice-surface history can therefore be used for:
%   - one core site;
%   - multiple surface/transect samples;
%   - future imported ice-sheet model histories.
%
% INPUTS
%
% ice_history
%   Structure produced by make_ice_surface_history, ice_surface_piecewise,
%   ice_surface_imported, or linear_ice_surface_history. Required fields:
%
%       time                    time nodes, oldest to present, yr BP
%       interval_time           interval durations, final value 0
%       ice_surface_m           ice surface at time nodes, m
%
%   If present, ice_surface_interval_m is used for interval cover depths.
%   Otherwise it is interpolated from the time-node values.
%
% sample_elevation_m
%   Scalar or vector of sample elevations/positions in m, relative to the
%   same vertical datum as ice_history.ice_surface_m.
%
% OUTPUT
%
% cover_history contains:
%
%   cover_depth_m                sample x time-node cover depth, m
%   cover_depth_interval_m       sample x interval cover depth, m
%   cover_depth_interval_cm      sample x interval cover depth, cm
%   exposure_interval_logical    sample x interval logical, true = exposed
%   exposed_or_not               cell array of exposed_or_not structures
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function cover_history = ice_surface_to_sample_cover(ice_history,sample_elevation_m,varargin)

% Check inputs
if nargin < 2
    error('ice_surface_to_sample_cover requires ice_history and sample_elevation_m.');
end

if ~isstruct(ice_history)
    error('ice_history must be a structure.');
end

required_fields = {'time','interval_time','ice_surface_m'};
for f = 1:numel(required_fields)
    if ~isfield(ice_history,required_fields{f})
        error('ice_history is missing required field "%s".',required_fields{f});
    end
end

if isempty(sample_elevation_m) || ~isnumeric(sample_elevation_m)
    error('sample_elevation_m must be a numeric scalar or vector.');
end

% Parse optional inputs
p = inputParser;
p.FunctionName = 'ice_surface_to_sample_cover';

addParameter(p,'ice_cover_threshold_m',0,@(x) isnumeric(x) && isscalar(x));
addParameter(p,'cover_density',0.917,@(x) isnumeric(x) && isscalar(x));
addParameter(p,'sample_names',{},@(x) isempty(x) || iscell(x) || isstring(x));

parse(p,varargin{:});

ice_cover_threshold_m = p.Results.ice_cover_threshold_m;
cover_density = p.Results.cover_density;
sample_names = p.Results.sample_names;


% Orient vectors consistently
time = ice_history.time(:)';
interval_time = ice_history.interval_time(:)';
ice_surface_m = ice_history.ice_surface_m(:)';

sample_elevation_m = sample_elevation_m(:);

if numel(interval_time) ~= numel(time)
    error('ice_history.interval_time must have the same length as ice_history.time.');
end

if numel(ice_surface_m) ~= numel(time)
    error('ice_history.ice_surface_m must have the same length as ice_history.time.');
end

% Interval-based ice surface. The forward model treats cover depth as
% approximately constant within each interval, so interval midpoints are the
% preferred representation.
if isfield(ice_history,'ice_surface_interval_m') && ~isempty(ice_history.ice_surface_interval_m)

    ice_surface_interval_m = ice_history.ice_surface_interval_m(:)';

else

    if isfield(ice_history,'time_mid') && ~isempty(ice_history.time_mid)
        time_mid = ice_history.time_mid(:)';
    else
        time_mid = time(1:end-1) - interval_time(1:end-1)./2;
    end

    % interp1 requires increasing x values. ice_history.time is oldest to
    % present, so flip to present-to-oldest for interpolation.
    ice_surface_interval_m = interp1(fliplr(time),fliplr(ice_surface_m), ...
        fliplr(fliplr(time_mid)),'linear');

end

if numel(ice_surface_interval_m) ~= numel(time)-1
    error('Interval ice-surface history must have length numel(time)-1.');
end


% Calculate cover depth. Positive cover means the ice surface is above the
% sample. A small threshold can optionally be used to prevent numerical
% noise around zero from switching exposure/burial state.
cover_depth_m = max(bsxfun(@minus,ice_surface_m,sample_elevation_m),0);
cover_depth_interval_m = max(bsxfun(@minus,ice_surface_interval_m,sample_elevation_m),0);

exposure_interval_logical = cover_depth_interval_m <= ice_cover_threshold_m;


% Build per-sample exposed_or_not structures
n_samples = numel(sample_elevation_m);
exposed_or_not = cell(1,n_samples);

for s = 1:n_samples

    interval_logical = logical(exposure_interval_logical(s,:));

    % Add final present-day node by repeating the final interval state
    full_logical = [interval_logical, interval_logical(end)];

    exposed_or_not{s} = build_exposure_struct(time,interval_time,full_logical);

end


% Store output
cover_history = struct();

cover_history.time = time;
cover_history.interval_time = interval_time;

if isfield(ice_history,'time_mid')
    cover_history.time_mid = ice_history.time_mid;
else
    cover_history.time_mid = time(1:end-1) - interval_time(1:end-1)./2;
end

cover_history.sample_elevation_m = sample_elevation_m;
cover_history.sample_names = sample_names;

cover_history.ice_surface_m = ice_surface_m;
cover_history.ice_surface_interval_m = ice_surface_interval_m;

cover_history.cover_depth_m = cover_depth_m;
cover_history.cover_depth_cm = cover_depth_m .* 100;
cover_history.cover_depth_interval_m = cover_depth_interval_m;
cover_history.cover_depth_interval_cm = cover_depth_interval_m .* 100;

cover_history.cover_density = cover_density;
cover_history.cover_density_interval = cover_density .* ones(size(cover_depth_interval_m));

cover_history.exposure_interval_logical = exposure_interval_logical;
cover_history.exposed_or_not = exposed_or_not;

cover_history.time_exposed = zeros(1,n_samples);
cover_history.time_buried = zeros(1,n_samples);

for s = 1:n_samples
    cover_history.time_exposed(s) = exposed_or_not{s}.time_exposed;
    cover_history.time_buried(s) = exposed_or_not{s}.time_buried;
end

% Convenience fields for scalar/single-sample use
if n_samples == 1
    cover_history.exposed_or_not_single = exposed_or_not{1};
    cover_history.exposed_or_not = exposed_or_not{1};
end

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%% Local functions %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function exposed_or_not = build_exposure_struct(time,interval_time,full_logical)

    % Build an exposed_or_not structure from a full exposure logical
    interval_logical = logical(full_logical(1:end-1));
    interval_duration = interval_time(1:end-1);

    if isempty(interval_logical)
        error('Exposure logical contains no real intervals.');
    end

    % Identify runs of consecutive exposure/burial states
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

    % Append final present-day node with zero duration
    reduced_logical = [reduced_logical, reduced_logical(end)];
    reduced_time = [reduced_time, 0];
    reduced_interval_time = [reduced_interval_time, 0];

    % Cumulative exposure and burial times are produced for diagnostics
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

    exposed_or_not.generator = 'ice_surface_to_sample_cover';

end
