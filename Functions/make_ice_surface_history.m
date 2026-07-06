%
% ice_history = make_ice_surface_history(model_inputs,scenario_idx,model_interval)
%
% Dispatches to the appropriate ice-surface-history generator and returns a
% standard ice_history structure.
%
% The aim is to keep ice-surface history generation separate from:
%   - core/transect data preparation;
%   - conversion to sample-specific cover histories;
%   - cosmogenic forward modelling.
%
% USER-FACING HISTORY MODES
%
% model_inputs.ice_history_mode = 'linear_thinning';
% model_inputs.ice_history_mode = 'multistage_piecewise';
% model_inputs.ice_history_mode = 'imported';
% model_inputs.ice_history_mode = 'cyclic_curve';
%
% REQUIRED CONVENTIONS
%
% User-facing model inputs should generally be in ka or m/ka. This function
% converts to years internally before creating ice_history.
%
% OUTPUT CONVENTION
%
% ice_history.time is always returned oldest to present, with interval_time
% including a final zero-duration present-day node. This is the same
% convention used by one_stage_logical.m and time_series_logical.m.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function ice_history = make_ice_surface_history(model_inputs,scenario_idx,model_interval,varargin)

% Check inputs
if nargin < 3
    error('make_ice_surface_history requires model_inputs, scenario_idx and model_interval.');
end

if ~isstruct(model_inputs)
    error('model_inputs must be a structure.');
end

if isempty(scenario_idx)
    scenario_idx = 1;
end

if isempty(model_interval) || model_interval <= 0
    error('model_interval must be positive.');
end


% Parse optional inputs
p = inputParser;
p.FunctionName = 'make_ice_surface_history';

addParameter(p,'sample_elevation_m',[],@(x) isempty(x) || isnumeric(x));

parse(p,varargin{:});

sample_elevation_m = p.Results.sample_elevation_m;


% Determine requested ice-history mode. Use ice_history_mode if present,
% otherwise fall back to cover_mode for compatibility with OneStage inputs.
if isfield(model_inputs,'ice_history_mode') && ~isempty(model_inputs.ice_history_mode)
    ice_history_mode = lower(char(model_inputs.ice_history_mode));
elseif isfield(model_inputs,'cover_mode') && ~isempty(model_inputs.cover_mode)
    ice_history_mode = lower(char(model_inputs.cover_mode));
else
    error('model_inputs must contain ice_history_mode or cover_mode.');
end

% Normalise common aliases
switch ice_history_mode
    case {'linear','linear_thinning','thinning'}
        ice_history_mode = 'linear_thinning';
    case {'piecewise','multistage','multistage_piecewise','piecewise_linear'}
        ice_history_mode = 'multistage_piecewise';
    case {'imported','external','ice_model','icesheet_model'}
        ice_history_mode = 'imported';
    case {'cyclic','cyclic_curve','curve','periodic'}
        ice_history_mode = 'cyclic_curve';
end


switch ice_history_mode

    case 'linear_thinning'

        ice_history = build_linear_history(model_inputs,scenario_idx,model_interval,sample_elevation_m);

    case 'multistage_piecewise'

        ice_history = build_piecewise_history(model_inputs,scenario_idx,model_interval,sample_elevation_m);

    case 'imported'

        ice_history = build_imported_history(model_inputs,scenario_idx,model_interval,sample_elevation_m);

    case 'cyclic_curve'

        ice_history = build_cyclic_history(model_inputs,scenario_idx,model_interval,sample_elevation_m);

    otherwise

        error('Unsupported ice_history_mode "%s".',ice_history_mode);

end

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%% Local functions %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function ice_history = build_linear_history(model_inputs,scenario_idx,model_interval,sample_elevation_m)

    % Build the current OneStage-style linear thinning history. Start time
    % and thinning end are expected as ka in user-facing model inputs.

    start_time_ka = get_model_value(model_inputs,'rand_start_t','start_time_ka',scenario_idx);
    start_time_yr = start_time_ka .* 1000;

    thinning_rate_mka = get_model_value(model_inputs,'rand_thinning_rate','thinning_rate_mka',scenario_idx);

    thinning_end_ka = get_model_value(model_inputs,'rand_thinning_end','thinning_end_ka',scenario_idx);
    thinning_end_yr = thinning_end_ka .* 1000;

    if isfield(model_inputs,'rand_initial_ice_surface_m')
        initial_ice_surface_m = get_model_value(model_inputs,'rand_initial_ice_surface_m','initial_ice_surface_m',scenario_idx);
    elseif isfield(model_inputs,'initial_ice_surface_m')
        initial_ice_surface_m = model_inputs.initial_ice_surface_m;
    else
        error('Linear thinning mode requires initial_ice_surface_m or rand_initial_ice_surface_m.');
    end

    if isfield(model_inputs,'final_ice_surface_m')
        final_ice_surface_m = model_inputs.final_ice_surface_m;
    else
        final_ice_surface_m = 0;
    end

    ice_history = linear_ice_surface_history( ...
        start_time_yr, ...
        thinning_rate_mka, ...
        thinning_end_yr, ...
        initial_ice_surface_m, ...
        model_interval, ...
        'final_ice_surface_m',final_ice_surface_m, ...
        'sample_elevation_m',sample_elevation_m);

    ice_history.mode = 'linear_thinning';

end


function ice_history = build_piecewise_history(model_inputs,scenario_idx,model_interval,sample_elevation_m)

    if ~isfield(model_inputs,'stages') || isempty(model_inputs.stages)
        error('multistage_piecewise mode requires model_inputs.stages.');
    end

    if isfield(model_inputs,'rand_start_t')
        start_time_yr = pick_value(model_inputs.rand_start_t,scenario_idx) .* 1000;
    elseif isfield(model_inputs,'start_time_ka')
        start_time_yr = pick_value(model_inputs.start_time_ka,scenario_idx) .* 1000;
    elseif isfield(model_inputs,'start_time_yr')
        start_time_yr = pick_value(model_inputs.start_time_yr,scenario_idx);
    else
        start_time_yr = [];
    end

    if isfield(model_inputs,'present_ice_surface_m')
        present_ice_surface_m = model_inputs.present_ice_surface_m;
    elseif isfield(model_inputs,'final_ice_surface_m')
        present_ice_surface_m = model_inputs.final_ice_surface_m;
    else
        present_ice_surface_m = 0;
    end

    if isfield(model_inputs,'min_ice_surface_m')
        min_ice_surface_m = model_inputs.min_ice_surface_m;
    else
        min_ice_surface_m = -Inf;
    end

    if isfield(model_inputs,'max_ice_surface_m')
        max_ice_surface_m = model_inputs.max_ice_surface_m;
    else
        max_ice_surface_m = Inf;
    end

    if isfield(model_inputs,'duration_policy') && ~isempty(model_inputs.duration_policy)
        duration_policy = model_inputs.duration_policy;
    elseif isfield(model_inputs,'piecewise_duration_policy') && ~isempty(model_inputs.piecewise_duration_policy)
        duration_policy = model_inputs.piecewise_duration_policy;
    else
        duration_policy = 'truncate_oldest';
    end

    ice_history = ice_surface_piecewise( ...
        model_inputs.stages, ...
        model_interval, ...
        'present_ice_surface_m',present_ice_surface_m, ...
        'start_time_yr',start_time_yr, ...
        'min_ice_surface_m',min_ice_surface_m, ...
        'max_ice_surface_m',max_ice_surface_m, ...
        'duration_policy',duration_policy, ...
        'scenario_idx',scenario_idx, ...
        'sample_elevation_m',sample_elevation_m, ...
        'name','Multistage piecewise ice-surface history', ...
        'short_name','Multistage');

end


function ice_history = build_imported_history(model_inputs,scenario_idx,model_interval,sample_elevation_m)

    % Find imported history structure. The imported object may be:
    %   - a single time-series structure;
    %   - a structure array of histories;
    %   - a cell array of history structures.
    %
    % If an ensemble is supplied, scenario_idx selects the relevant member by
    % default. A wrapper such as run_icesurface.m can also supply
    % model_inputs.rand_imported_index to sample/reuse ensemble members.
    if isfield(model_inputs,'imported_ice_surface')
        imported_source = model_inputs.imported_ice_surface;
    elseif isfield(model_inputs,'ice_surface_history')
        imported_source = model_inputs.ice_surface_history;
    elseif isfield(model_inputs,'ice_surface')
        imported_source = model_inputs.ice_surface;
    else
        error('imported mode requires model_inputs.imported_ice_surface, ice_surface_history, or ice_surface.');
    end

    imported_index = get_imported_index(model_inputs,scenario_idx);
    imported_history = select_imported_history(imported_source,imported_index);

    if isfield(model_inputs,'rand_start_t')
        start_time_yr = pick_value(model_inputs.rand_start_t,scenario_idx) .* 1000;
    elseif isfield(model_inputs,'start_time_ka')
        start_time_yr = pick_value(model_inputs.start_time_ka,scenario_idx) .* 1000;
    elseif isfield(model_inputs,'start_time_yr')
        start_time_yr = pick_value(model_inputs.start_time_yr,scenario_idx);
    else
        start_time_yr = [];
    end

    if isfield(model_inputs,'imported_interp_method')
        interp_method = model_inputs.imported_interp_method;
    else
        interp_method = 'linear';
    end

    if isfield(model_inputs,'imported_youngest_policy')
        youngest_policy = model_inputs.imported_youngest_policy;
    else
        youngest_policy = 'extend';
    end

    if isfield(model_inputs,'imported_oldest_policy')
        oldest_policy = model_inputs.imported_oldest_policy;
    else
        oldest_policy = 'error';
    end

    ice_history = ice_surface_imported( ...
        imported_history, ...
        start_time_yr, ...
        model_interval, ...
        'interp_method',interp_method, ...
        'youngest_policy',youngest_policy, ...
        'oldest_policy',oldest_policy, ...
        'sample_elevation_m',sample_elevation_m);

    ice_history.imported_index = imported_index;
    ice_history.mode = 'imported';

end


function ice_history = build_cyclic_history(model_inputs,scenario_idx,model_interval,sample_elevation_m)

    if isfield(model_inputs,'rand_start_t')
        start_time_yr = pick_value(model_inputs.rand_start_t,scenario_idx) .* 1000;
    elseif isfield(model_inputs,'start_time_ka')
        start_time_yr = pick_value(model_inputs.start_time_ka,scenario_idx) .* 1000;
    elseif isfield(model_inputs,'start_time_yr')
        start_time_yr = pick_value(model_inputs.start_time_yr,scenario_idx);
    else
        error('cyclic_curve mode requires rand_start_t, start_time_ka, or start_time_yr.');
    end

    baseline_m = get_optional_model_value(model_inputs,'rand_baseline_m','baseline_m',scenario_idx,0);
    amplitude_m = get_optional_model_value(model_inputs,'rand_amplitude_m','amplitude_m',scenario_idx,100);

    if isfield(model_inputs,'rand_period_ka')
        period_yr = pick_value(model_inputs.rand_period_ka,scenario_idx) .* 1000;
    elseif isfield(model_inputs,'period_ka')
        period_yr = pick_value(model_inputs.period_ka,scenario_idx) .* 1000;
    elseif isfield(model_inputs,'rand_period_yr')
        period_yr = pick_value(model_inputs.rand_period_yr,scenario_idx);
    elseif isfield(model_inputs,'period_yr')
        period_yr = pick_value(model_inputs.period_yr,scenario_idx);
    else
        error('cyclic_curve mode requires period_ka or period_yr, or sampled equivalents.');
    end

    phase = get_optional_model_value(model_inputs,'rand_phase','phase',scenario_idx,0);

    if isfield(model_inputs,'curve_type')
        curve_type = model_inputs.curve_type;
    else
        curve_type = 'raised_cosine';
    end

    if isfield(model_inputs,'min_ice_surface_m')
        min_ice_surface_m = model_inputs.min_ice_surface_m;
    else
        min_ice_surface_m = -Inf;
    end

    if isfield(model_inputs,'max_ice_surface_m')
        max_ice_surface_m = model_inputs.max_ice_surface_m;
    else
        max_ice_surface_m = Inf;
    end

    ice_history = ice_surface_cyclic( ...
        start_time_yr, ...
        baseline_m, ...
        amplitude_m, ...
        period_yr, ...
        phase, ...
        model_interval, ...
        'curve_type',curve_type, ...
        'min_ice_surface_m',min_ice_surface_m, ...
        'max_ice_surface_m',max_ice_surface_m, ...
        'sample_elevation_m',sample_elevation_m);

end


function imported_index = get_imported_index(model_inputs,scenario_idx)

    if isfield(model_inputs,'rand_imported_index') && ~isempty(model_inputs.rand_imported_index)
        imported_index = pick_value(model_inputs.rand_imported_index,scenario_idx);
    elseif isfield(model_inputs,'imported_index') && ~isempty(model_inputs.imported_index)
        imported_index = pick_value(model_inputs.imported_index,scenario_idx);
    else
        imported_index = scenario_idx;
    end

    imported_index = round(imported_index);

    if imported_index < 1
        error('Imported ice-surface history index must be >= 1.');
    end

end


function imported_history = select_imported_history(imported_source,imported_index)

    if iscell(imported_source)

        n_histories = numel(imported_source);
        if imported_index > n_histories
            error('Imported ice-surface history index exceeds number of cell-array ensemble members.');
        end
        imported_history = imported_source{imported_index};

    elseif isstruct(imported_source) && numel(imported_source) > 1 && ...
            ~(isfield(imported_source,'data') || (isfield(imported_source,'time') && isfield(imported_source,'ice_surface_m')))

        n_histories = numel(imported_source);
        if imported_index > n_histories
            error('Imported ice-surface history index exceeds number of structure-array ensemble members.');
        end
        imported_history = imported_source(imported_index);

    elseif isstruct(imported_source) && numel(imported_source) > 1

        % A structure array where each element is itself a valid history.
        n_histories = numel(imported_source);
        if imported_index > n_histories
            error('Imported ice-surface history index exceeds number of structure-array ensemble members.');
        end
        imported_history = imported_source(imported_index);

    else

        % Single imported history.
        if imported_index ~= 1
            error('A single imported ice-surface history was supplied, but imported_index is not 1.');
        end
        imported_history = imported_source;

    end

    if ~isstruct(imported_history)
        error('Selected imported ice-surface history must be a structure.');
    end

end


function value = get_model_value(model_inputs,primary_field,secondary_field,scenario_idx)

    if isfield(model_inputs,primary_field)
        value = pick_value(model_inputs.(primary_field),scenario_idx);
    elseif isfield(model_inputs,secondary_field)
        value = pick_value(model_inputs.(secondary_field),scenario_idx);
    else
        error('model_inputs must contain "%s" or "%s".',primary_field,secondary_field);
    end

end



function value = get_optional_model_value(model_inputs,primary_field,secondary_field,scenario_idx,default_value)

    if isfield(model_inputs,primary_field)
        value = pick_value(model_inputs.(primary_field),scenario_idx);
    elseif isfield(model_inputs,secondary_field)
        value = pick_value(model_inputs.(secondary_field),scenario_idx);
    else
        value = default_value;
    end

end

function value = pick_value(x,scenario_idx)

    if isempty(x)
        error('Empty model parameter value.');
    end

    if isscalar(x)
        value = x;
    else
        x = x(:);
        if scenario_idx > numel(x)
            error('scenario_idx exceeds length of model parameter array.');
        end
        value = x(scenario_idx);
    end

end
