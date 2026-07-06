%
% ice_history = ice_surface_imported(imported_history,start_time_yr,model_interval)
%
% Creates a standard ice_history structure from a user-supplied ice-surface
% time series. This is intended for histories from ice-sheet models,
% geomorphic reconstructions, or any external source where ice-surface
% elevation is provided through time.
%
% REQUIRED INPUT FORMAT
%
% imported_history can be either:
%
%   1) a structure with:
%        imported_history.data(:,1) = time, yr BP
%        imported_history.data(:,2) = ice-surface elevation, m
%
%   2) a structure with:
%        imported_history.time
%        imported_history.ice_surface_m
%
% The ice-surface elevation must use the same vertical datum as the sample
% elevations used later by ice_surface_to_sample_cover.m.
%
% INPUTS
%
% start_time_yr
%   Oldest model time to extract, in years BP. If empty, the oldest
%   available imported time is used.
%
% model_interval
%   Model interval in years. Should generally match the main cosmogenic
%   forward-model interval.
%
% OPTIONAL NAME-VALUE INPUTS
%
% 'interp_method'
%   Interpolation method. Default = 'linear'.
%
% 'youngest_policy'
%   What to do if the imported series starts after 0 yr BP:
%       'extend'  = extend youngest value to 0 yr BP; default
%       'error'   = stop with an error
%
% 'oldest_policy'
%   What to do if start_time_yr is older than the imported record:
%       'error'   = stop with an error; default
%       'extend'  = extend oldest value to start_time_yr
%
% 'sample_elevation_m'
%   Optional scalar/vector sample elevation. If provided, cover histories are
%   calculated and added using ice_surface_to_sample_cover.m.
%
% OUTPUT
%
% ice_history follows the standard IceSurface output convention:
%   time, interval_time, time_mid, ice_surface_m, ice_surface_interval_m
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function ice_history = ice_surface_imported(imported_history,start_time_yr,model_interval,varargin)

% Check inputs
if nargin < 3
    error('ice_surface_imported requires imported_history, start_time_yr and model_interval.');
end

if ~isstruct(imported_history)
    error('imported_history must be a structure.');
end

if isempty(model_interval) || model_interval <= 0
    error('model_interval must be positive.');
end


% Parse optional inputs
p = inputParser;
p.FunctionName = 'ice_surface_imported';

addParameter(p,'interp_method','linear',@(x) ischar(x) || isstring(x));
addParameter(p,'youngest_policy','extend',@(x) ischar(x) || isstring(x));
addParameter(p,'oldest_policy','error',@(x) ischar(x) || isstring(x));
addParameter(p,'sample_elevation_m',[],@(x) isempty(x) || isnumeric(x));
addParameter(p,'name','Imported ice-surface history',@(x) ischar(x) || isstring(x));
addParameter(p,'short_name','Imported',@(x) ischar(x) || isstring(x));

parse(p,varargin{:});

interp_method = char(p.Results.interp_method);
youngest_policy = lower(char(p.Results.youngest_policy));
oldest_policy = lower(char(p.Results.oldest_policy));
sample_elevation_m = p.Results.sample_elevation_m;
history_name = char(p.Results.name);
short_name = char(p.Results.short_name);


% Extract imported time and ice-surface vectors
if isfield(imported_history,'data') && size(imported_history.data,2) >= 2

    imported_time = imported_history.data(:,1);
    imported_surface = imported_history.data(:,2);

elseif isfield(imported_history,'time') && isfield(imported_history,'ice_surface_m')

    imported_time = imported_history.time(:);
    imported_surface = imported_history.ice_surface_m(:);

elseif isfield(imported_history,'time_yr') && isfield(imported_history,'ice_surface_m')

    imported_time = imported_history.time_yr(:);
    imported_surface = imported_history.ice_surface_m(:);

else

    error('Could not identify imported time and ice-surface fields.');

end


% Remove NaNs and sort youngest to oldest for interpolation
valid = ~isnan(imported_time) & ~isnan(imported_surface);
imported_time = imported_time(valid);
imported_surface = imported_surface(valid);

if numel(imported_time) < 2
    error('Imported ice-surface history must contain at least two valid points.');
end

[imported_time,sort_idx] = sort(imported_time(:));
imported_surface = imported_surface(sort_idx);

% Remove duplicate time points by keeping the first occurrence. Duplicate
% model times should ideally be fixed at the source, but this prevents
% interp1 from failing in exploratory use.
[imported_time,unique_idx] = unique(imported_time,'stable');
imported_surface = imported_surface(unique_idx);


% Determine model start time.
if isempty(start_time_yr)
    start_time_yr = max(imported_time);
end

if start_time_yr <= 0
    error('start_time_yr must be positive.');
end

start_time_yr_rounded = round(start_time_yr ./ model_interval) .* model_interval;

if start_time_yr_rounded <= 0
    start_time_yr_rounded = model_interval;
end


% Handle youngest/present boundary
if min(imported_time) > 0

    switch youngest_policy

        case 'extend'
            imported_time = [0; imported_time];
            imported_surface = [imported_surface(1); imported_surface];

        case 'error'
            error('Imported ice-surface history does not reach 0 yr BP.');

        otherwise
            error('Unsupported youngest_policy "%s".',youngest_policy);

    end

end


% Handle oldest boundary
if max(imported_time) < start_time_yr_rounded

    switch oldest_policy

        case 'extend'
            imported_time = [imported_time; start_time_yr_rounded];
            imported_surface = [imported_surface; imported_surface(end)];

        case 'error'
            error('start_time_yr is older than the imported ice-surface record.');

        otherwise
            error('Unsupported oldest_policy "%s".',oldest_policy);

    end

end


% Main model time vector: oldest to present
time = fliplr(0:model_interval:start_time_yr_rounded);
interval_time = [abs(diff(time)), 0];
time_mid = time(1:end-1) - interval_time(1:end-1)./2;


% Interpolate to time nodes and interval midpoints
ice_surface_m = interp1(imported_time,imported_surface,time,interp_method);
ice_surface_interval_m = interp1(imported_time,imported_surface,time_mid,interp_method);

if any(isnan(ice_surface_m)) || any(isnan(ice_surface_interval_m))
    error('Imported ice-surface interpolation produced NaN values. Check time coverage and interpolation settings.');
end


% Store output
ice_history = struct();

ice_history.time = time;
ice_history.interval_time = interval_time;
ice_history.time_mid = time_mid;

ice_history.ice_surface_m = ice_surface_m;
ice_history.ice_surface_interval_m = ice_surface_interval_m;

ice_history.mode = 'imported';
ice_history.name = history_name;
ice_history.short_name = short_name;

if isfield(imported_history,'name'), ice_history.source_name = imported_history.name; end
if isfield(imported_history,'short_name'), ice_history.source_short_name = imported_history.short_name; end
if isfield(imported_history,'unit'), ice_history.unit = imported_history.unit; end
if isfield(imported_history,'datum'), ice_history.datum = imported_history.datum; end

ice_history.imported_time = imported_time;
ice_history.imported_ice_surface_m = imported_surface;

ice_history.start_time_yr = start_time_yr;
ice_history.start_time_yr_rounded = start_time_yr_rounded;
ice_history.model_interval = model_interval;
ice_history.interp_method = interp_method;
ice_history.youngest_policy = youngest_policy;
ice_history.oldest_policy = oldest_policy;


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
