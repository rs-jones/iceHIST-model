%
% ice_history = ice_surface_cyclic(start_time_yr,baseline_m,amplitude_m, ...
%     period_yr,phase,model_interval)
%
% Generates an analytical cyclic ice-surface history. This provides a more
% flexible alternative to hardcoded multistage histories when the scientific
% question is exploratory, for example:
%
%   "Could a quasi-cyclic ice-surface oscillation explain the data?"
%
% This should be used cautiously: the curve is a parameterised hypothesis.
%
% INPUTS
%
% start_time_yr
%   Oldest model time, years BP.
%
% baseline_m
%   Baseline ice-surface elevation, m.
%
% amplitude_m
%   Amplitude of the oscillation, m.
%
% period_yr
%   Cycle period, years.
%
% phase
%   Phase as a fraction of one cycle. phase = 0 means the cosine-style
%   curves are at their maximum at the present.
%
% model_interval
%   Model interval, years.
%
% OPTIONAL NAME-VALUE INPUTS
%
% 'curve_type'
%   'raised_cosine'  default; range baseline to baseline + amplitude
%   'cosine'         range baseline - amplitude to baseline + amplitude
%   'sine'           range baseline - amplitude to baseline + amplitude
%   'sawtooth'       linear decline from high to low within each cycle
%
% 'min_ice_surface_m' and 'max_ice_surface_m'
%   Optional caps on the generated surface.
%
% 'sample_elevation_m'
%   Optional sample elevation(s). If provided, cover histories are added
%   using ice_surface_to_sample_cover.m.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function ice_history = ice_surface_cyclic(start_time_yr,baseline_m,amplitude_m, ...
    period_yr,phase,model_interval,varargin)

% Check inputs
if nargin < 6
    error('ice_surface_cyclic requires start_time_yr, baseline_m, amplitude_m, period_yr, phase and model_interval.');
end

if isempty(start_time_yr) || start_time_yr <= 0
    error('start_time_yr must be positive.');
end

if isempty(period_yr) || period_yr <= 0
    error('period_yr must be positive.');
end

if isempty(model_interval) || model_interval <= 0
    error('model_interval must be positive.');
end

if isempty(amplitude_m) || amplitude_m < 0
    error('amplitude_m must be zero or positive.');
end


% Parse optional inputs
p = inputParser;
p.FunctionName = 'ice_surface_cyclic';

addParameter(p,'curve_type','raised_cosine',@(x) ischar(x) || isstring(x));
addParameter(p,'min_ice_surface_m',-Inf,@(x) isnumeric(x) && isscalar(x));
addParameter(p,'max_ice_surface_m',Inf,@(x) isnumeric(x) && isscalar(x));
addParameter(p,'sample_elevation_m',[],@(x) isempty(x) || isnumeric(x));
addParameter(p,'name','Cyclic ice-surface history',@(x) ischar(x) || isstring(x));
addParameter(p,'short_name','Cyclic',@(x) ischar(x) || isstring(x));

parse(p,varargin{:});

curve_type = lower(char(p.Results.curve_type));
min_ice_surface_m = p.Results.min_ice_surface_m;
max_ice_surface_m = p.Results.max_ice_surface_m;
sample_elevation_m = p.Results.sample_elevation_m;
history_name = char(p.Results.name);
short_name = char(p.Results.short_name);


% Round start time to the model interval
start_time_yr_rounded = round(start_time_yr ./ model_interval) .* model_interval;

if start_time_yr_rounded <= 0
    start_time_yr_rounded = model_interval;
end


% Time vector, oldest to present
time = fliplr(0:model_interval:start_time_yr_rounded);
interval_time = [abs(diff(time)), 0];
time_mid = time(1:end-1) - interval_time(1:end-1)./2;


% Calculate surface at nodes and interval midpoints
ice_surface_m = calc_curve(time,baseline_m,amplitude_m,period_yr,phase,curve_type);
ice_surface_interval_m = calc_curve(time_mid,baseline_m,amplitude_m,period_yr,phase,curve_type);

% Apply optional caps
ice_surface_m = min(max(ice_surface_m,min_ice_surface_m),max_ice_surface_m);
ice_surface_interval_m = min(max(ice_surface_interval_m,min_ice_surface_m),max_ice_surface_m);


% Store output
ice_history = struct();

ice_history.time = time;
ice_history.interval_time = interval_time;
ice_history.time_mid = time_mid;

ice_history.ice_surface_m = ice_surface_m;
ice_history.ice_surface_interval_m = ice_surface_interval_m;

ice_history.mode = 'cyclic_curve';
ice_history.name = history_name;
ice_history.short_name = short_name;

ice_history.start_time_yr = start_time_yr;
ice_history.start_time_yr_rounded = start_time_yr_rounded;
ice_history.baseline_m = baseline_m;
ice_history.amplitude_m = amplitude_m;
ice_history.period_yr = period_yr;
ice_history.phase = phase;
ice_history.model_interval = model_interval;
ice_history.curve_type = curve_type;
ice_history.min_ice_surface_m = min_ice_surface_m;
ice_history.max_ice_surface_m = max_ice_surface_m;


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

function surface_m = calc_curve(time_yr,baseline_m,amplitude_m,period_yr,phase,curve_type)

    theta = 2 .* pi .* (time_yr ./ period_yr + phase);

    switch curve_type

        case 'raised_cosine'
            % Range: baseline to baseline + amplitude. phase = 0 gives a
            % high ice surface at present.
            surface_m = baseline_m + amplitude_m .* (1 + cos(theta)) ./ 2;

        case 'cosine'
            % Range: baseline - amplitude to baseline + amplitude
            surface_m = baseline_m + amplitude_m .* cos(theta);

        case 'sine'
            % Range: baseline - amplitude to baseline + amplitude
            surface_m = baseline_m + amplitude_m .* sin(theta);

        case 'sawtooth'
            % Simple toolbox-free sawtooth. Range: baseline to
            % baseline + amplitude. phase = 0 starts high at present and
            % declines linearly through the cycle.
            cycle_pos = mod(time_yr ./ period_yr + phase,1);
            surface_m = baseline_m + amplitude_m .* (1 - cycle_pos);

        otherwise
            error('Unsupported cyclic curve_type "%s".',curve_type);

    end

end
