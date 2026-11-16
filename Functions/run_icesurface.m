%
% MC_results = run_icesurface(data_type,sample_data,model_inputs,model_interval,n_iterations,plotfig)
% MC_results = run_icesurface(["core","transect"],core_data,transect_data,model_inputs,model_interval,n_iterations,plotfig)
%
% Wrapper for the IceSurface model family.
%
% This wrapper prepares measured sample data, generates Monte Carlo ice-
% surface-history parameters, and calls:
%
%   icesurface_core.m
%   icesurface_transect.m
%
% depending on data_type.
%
% IceSurface histories differ from DynamicPeriods and TimeSeries histories
% because the model driver is ice-surface elevation through time. Exposure/
% burial and cover depth are then derived from:
%
%   cover depth = max(0, ice surface elevation - sample elevation)
%
% Supported ice-history modes:
%
%   'linear_thinning'       simple one-stage linear thinning
%   'multistage_piecewise'  user-defined piecewise linear stages
%   'cyclic_curve'          analytical cyclic curve
%   'imported'              imported ice-surface history or ensemble
%
% For combined core + transect runs, random ice-history parameters are
% generated once and shared by both datasets.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function MC_results = run_icesurface(data_type,sample_data_a,varargin)

  % -----------------------------------------------------------------------
  % Parse inputs
  % -----------------------------------------------------------------------

  if nargin < 6
      error('run_icesurface has too few inputs.');
  end

  data_type = string(data_type);
  data_type = lower(data_type);

  run_core = any(strcmp(data_type,"core"));
  run_transect = any(strcmp(data_type,"transect"));

  if ~(run_core || run_transect)
      error('data_type must contain "core", "transect", or both.');
  end

  if run_core && run_transect

      if nargin < 7 || nargin > 8
          error('Combined run requires: run_icesurface(["core","transect"],core_data,transect_data,model_inputs,model_interval,n_iterations,plotfig)');
      end

      sample_data_core = sample_data_a;
      sample_data_transect = varargin{1};
      model_inputs = varargin{2};
      model_interval = varargin{3};
      n_iterations = varargin{4};

      if numel(varargin) >= 5
          plotfig = varargin{5};
      else
          plotfig = false;
      end

  else

      if nargin < 6 || nargin > 7
          error('Single-dataset run requires: run_icesurface("core",sample_data,model_inputs,model_interval,n_iterations,plotfig)');
      end

      model_inputs = varargin{1};
      model_interval = varargin{2};
      n_iterations = varargin{3};

      if numel(varargin) >= 4
          plotfig = varargin{4};
      else
          plotfig = false;
      end

      if run_core
          sample_data_core = sample_data_a;
          sample_data_transect = [];
      else
          sample_data_core = [];
          sample_data_transect = sample_data_a;
      end

  end

  if isempty(model_interval)
      model_interval = 1000;
  end
  if model_interval ~= 1000 && model_interval ~= 100 && model_interval ~= 10
      error('model_interval must be 10, 100 or 1000 years!');
  end
  if isempty(plotfig)
      plotfig = false;
  end

  if nargin < 5 || isempty(n_iterations)
      n_iterations = infer_default_iterations(model_inputs);
  end


  % -----------------------------------------------------------------------
  % Interpret and check model settings
  % -----------------------------------------------------------------------

  if ~isfield(model_inputs,'ice_history_mode') || isempty(model_inputs.ice_history_mode)
      if isfield(model_inputs,'cover_mode') && ~isempty(model_inputs.cover_mode)
          model_inputs.ice_history_mode = model_inputs.cover_mode;
      else
          model_inputs.ice_history_mode = 'multistage_piecewise';
      end
  end

  model_inputs.ice_history_mode = normalise_ice_history_mode(model_inputs.ice_history_mode);

  if ~isfield(model_inputs,'nuclides') || isempty(model_inputs.nuclides)
      model_inputs.nuclides = ["10Be","14C","26Al"];
  end

  requested_nuclides = string(model_inputs.nuclides);
  requested_nuclides = replace(requested_nuclides," ","");

  model10 = any(strcmpi(requested_nuclides,"10Be"));
  model14 = any(strcmpi(requested_nuclides,"14C"));
  model26 = any(strcmpi(requested_nuclides,"26Al"));

  if ~(model10 || model14 || model26)
      error('No recognised nuclides requested. Use "10Be", "14C" and/or "26Al".');
  end

  model_inputs.model10 = model10;
  model_inputs.model14 = model14;
  model_inputs.model26 = model26;

  % Densities used for cover and erosion
  if ~isfield(model_inputs,'density_snow') || isempty(model_inputs.density_snow)
      model_inputs.density_snow = 0.27;
  end
  if ~isfield(model_inputs,'density_ice') || isempty(model_inputs.density_ice)
      model_inputs.density_ice = 0.917;
  end
  if ~isfield(model_inputs,'rock_density') || isempty(model_inputs.rock_density)
      model_inputs.rock_density = 2.7;
  end

  % Forward-model options. IceSurface histories are time-varying cover by
  % definition, so full interval resolution is required.
  if exist('infer_fm_options','file') == 2
      fm_options = infer_fm_options(model_inputs);
  else
      fm_options = infer_fm_options_local(model_inputs);
  end
  fm_options.time_dependent_cover = true;
  fm_options.use_full_intervals = true;

  model_inputs.fm_options = fm_options;


  % -----------------------------------------------------------------------
  % Generate shared random scenario parameters
  % -----------------------------------------------------------------------

  model_inputs = generate_ice_history_randoms(model_inputs,n_iterations);
  model_inputs = generate_common_randoms(model_inputs,n_iterations);


  % -----------------------------------------------------------------------
  % Prepare datasets
  % -----------------------------------------------------------------------

  if run_core
      check_requested_nuclides(sample_data_core,model10,model14,model26,'core');
      core_data = prepare_model_data(sample_data_core,model10,model14,model26);

      % If the user has not supplied a core-site elevation explicitly, infer
      % it from the input data. This is important for IceSurface models
      % because exposure/burial is determined by comparing ice-surface
      % elevation with the sample/site elevation. The inferred value must use
      % the same vertical datum as the ice-surface history.
      if ~has_valid_numeric_field(model_inputs,'site_elevation_m') && ...
         ~has_valid_numeric_field(model_inputs,'site_elevation')
          model_inputs.site_elevation_m = infer_core_site_elevation(core_data);
      end

  else
      core_data = [];
  end

  if run_transect
      check_requested_nuclides(sample_data_transect,model10,model14,model26,'transect');
      transect_data = prepare_model_data(sample_data_transect,model10,model14,model26);

      % For vertical IceSurface transects, the sample-position/elevation
      % vector should normally come from the input data position column. The
      % user can override this with inputsMC.sample_positions_m if needed.
      if ~has_valid_numeric_field(model_inputs,'sample_positions_m')
          model_inputs.sample_positions_m = infer_transect_sample_positions(transect_data);
      end

  else
      transect_data = [];
  end


  % -----------------------------------------------------------------------
  % Run model engines
  % -----------------------------------------------------------------------

  MC_results = struct();

  MC_results.model_family = 'IceSurface';
  MC_results.model_type = 'icesurface';

  % Preserve production-rate provenance from get_pars.m, including any user
  % overrides
  MC_results.production_rates_applied = collect_production_rates(sample_data_core,sample_data_transect);

  MC_results.ice_history_mode = model_inputs.ice_history_mode;
  MC_results.cover_mode = model_inputs.ice_history_mode;
  MC_results.data_type = data_type;
  MC_results.model_interval = model_interval;
  MC_results.n_iterations = n_iterations;
  MC_results.nuclides_modelled = requested_nuclides;
  MC_results.fm_options = fm_options;

  % Store shared scenario arrays for reproducibility/plotting
  MC_results = copy_random_fields(MC_results,model_inputs);

  if run_core

      core_fig = [];
      if plotfig
          core_fig = plot_core_concs(sample_data_core,1);
          drawnow;
      end

      MC_results.core_data = core_data;
      MC_results.bestfits_core = icesurface_core(core_data,model_inputs,model_interval,n_iterations,core_fig);

  end

  if run_transect

      MC_results.transect_data = transect_data;
      % The transect engine creates the live figure when requested
      transect_fig = [];
      if plotfig
          transect_fig = true;
      end
      MC_results.bestfits_transect = icesurface_transect(transect_data,model_inputs,model_interval,n_iterations,transect_fig);

  end

  if run_core && run_transect

      MC_results.bestfits_combined = combine_core_transect_results( ...
          MC_results.bestfits_core,MC_results.bestfits_transect);
      MC_results.bestfits_combined = recompute_combined_mc_formal_fit( ...
          MC_results.bestfits_combined,MC_results.bestfits_core,MC_results.bestfits_transect, ...
          core_data,transect_data,model_inputs);

      disp('Combined core + transect consistency fields calculated.');

  end

  MC_results.model_inputs = model_inputs;

  % MC result summaries
  MC_results = summarise_mc_results(MC_results);

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%% Local functions %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function mode = normalise_ice_history_mode(mode)

    if isstring(mode)
        mode = char(mode);
    elseif iscell(mode)
        mode = mode{1};
    end

    mode = lower(strtrim(mode));

    switch mode
        case {'linear','linear-thinning','linear thinning','linear_thinning','thinning'}
            mode = 'linear_thinning';
        case {'piecewise','multistage','multistage_piecewise','piecewise_linear'}
            mode = 'multistage_piecewise';
        case {'cyclic','cyclic_curve','curve','periodic'}
            mode = 'cyclic_curve';
        case {'imported','external','ice_model','icesheet_model'}
            mode = 'imported';
        otherwise
            error('Unsupported ice_history_mode "%s".',mode);
    end

end


function n_iterations = infer_default_iterations(model_inputs)

    if isfield(model_inputs,'ice_history_mode') && strcmpi(model_inputs.ice_history_mode,'imported')
        n_iterations = get_imported_ensemble_size(model_inputs);
    else
        error('n_iterations is required unless imported ice-surface ensemble size can be inferred.');
    end

end


function model_inputs = generate_ice_history_randoms(model_inputs,n_iterations)

    mode = model_inputs.ice_history_mode;

    switch mode

        case 'linear_thinning'

            require_bounds(model_inputs,'start_time_bnds');
            require_bounds(model_inputs,'thinning_rate_bnds');
            require_bounds(model_inputs,'thinning_end_bnds');

            model_inputs.rand_start_t = param_rand_gen(model_inputs.start_time_bnds(1),model_inputs.start_time_bnds(2),n_iterations);
            model_inputs.rand_thinning_rate = param_rand_gen(model_inputs.thinning_rate_bnds(1),model_inputs.thinning_rate_bnds(2),n_iterations);
            model_inputs.rand_thinning_end = param_rand_gen(model_inputs.thinning_end_bnds(1),model_inputs.thinning_end_bnds(2),n_iterations);

            if isfield(model_inputs,'initial_ice_surface_bnds') && ~isempty(model_inputs.initial_ice_surface_bnds)
                require_bounds(model_inputs,'initial_ice_surface_bnds');
                model_inputs.rand_initial_ice_surface_m = param_rand_gen(model_inputs.initial_ice_surface_bnds(1),model_inputs.initial_ice_surface_bnds(2),n_iterations);
            elseif ~isfield(model_inputs,'initial_ice_surface_m') || isempty(model_inputs.initial_ice_surface_m)
                error('linear_thinning requires initial_ice_surface_m or initial_ice_surface_bnds.');
            end

            if ~isfield(model_inputs,'final_ice_surface_m') || isempty(model_inputs.final_ice_surface_m)
                model_inputs.final_ice_surface_m = 0;
            end

        case 'multistage_piecewise'

            if isfield(model_inputs,'start_time_bnds') && ~isempty(model_inputs.start_time_bnds)
                require_bounds(model_inputs,'start_time_bnds');
                model_inputs.rand_start_t = param_rand_gen(model_inputs.start_time_bnds(1),model_inputs.start_time_bnds(2),n_iterations);
            end

            if ~isfield(model_inputs,'stages') || isempty(model_inputs.stages)
                error('multistage_piecewise requires model_inputs.stages.');
            end

            model_inputs.stages = sample_piecewise_stage_bounds(model_inputs.stages,n_iterations);

            if ~isfield(model_inputs,'present_ice_surface_m') || isempty(model_inputs.present_ice_surface_m)
                model_inputs.present_ice_surface_m = 0;
            end

        case 'cyclic_curve'

            require_bounds(model_inputs,'start_time_bnds');
            require_bounds(model_inputs,'period_bnds');

            model_inputs.rand_start_t = param_rand_gen(model_inputs.start_time_bnds(1),model_inputs.start_time_bnds(2),n_iterations);
            model_inputs.rand_period_ka = param_rand_gen(model_inputs.period_bnds(1),model_inputs.period_bnds(2),n_iterations);

            if isfield(model_inputs,'baseline_bnds') && ~isempty(model_inputs.baseline_bnds)
                require_bounds(model_inputs,'baseline_bnds');
                model_inputs.rand_baseline_m = param_rand_gen(model_inputs.baseline_bnds(1),model_inputs.baseline_bnds(2),n_iterations);
            end

            if isfield(model_inputs,'amplitude_bnds') && ~isempty(model_inputs.amplitude_bnds)
                require_bounds(model_inputs,'amplitude_bnds');
                model_inputs.rand_amplitude_m = param_rand_gen(model_inputs.amplitude_bnds(1),model_inputs.amplitude_bnds(2),n_iterations);
            elseif ~isfield(model_inputs,'amplitude_m') || isempty(model_inputs.amplitude_m)
                error('cyclic_curve requires amplitude_m or amplitude_bnds.');
            end

            if isfield(model_inputs,'phase_bnds') && ~isempty(model_inputs.phase_bnds)
                require_bounds(model_inputs,'phase_bnds');
                model_inputs.rand_phase = param_rand_gen(model_inputs.phase_bnds(1),model_inputs.phase_bnds(2),n_iterations);
            end

        case 'imported'

            n_histories = get_imported_ensemble_size(model_inputs);

            if isfield(model_inputs,'imported_sampling') && strcmpi(model_inputs.imported_sampling,'random')
                model_inputs.rand_imported_index = randi(n_histories,n_iterations,1);
            else
                % Default = sequential through the ensemble, cycling if
                % n_iterations exceeds the number of histories
                model_inputs.rand_imported_index = mod((1:n_iterations)' - 1,n_histories) + 1;
            end

            if isfield(model_inputs,'start_time_bnds') && ~isempty(model_inputs.start_time_bnds)
                require_bounds(model_inputs,'start_time_bnds');
                model_inputs.rand_start_t = param_rand_gen(model_inputs.start_time_bnds(1),model_inputs.start_time_bnds(2),n_iterations);
            end

    end

end


function model_inputs = generate_common_randoms(model_inputs,n_iterations)

    if isfield(model_inputs,'snow_depth_bnds') && ~isempty(model_inputs.snow_depth_bnds)
        require_bounds(model_inputs,'snow_depth_bnds');
        model_inputs.rand_snow_depth = param_rand_gen(model_inputs.snow_depth_bnds(1),model_inputs.snow_depth_bnds(2),n_iterations);
    end

    if isfield(model_inputs,'subaerial_erosion_bnds') && ~isempty(model_inputs.subaerial_erosion_bnds)
        require_bounds(model_inputs,'subaerial_erosion_bnds');
        model_inputs.rand_subaerial_ero = param_rand_gen(model_inputs.subaerial_erosion_bnds(1),model_inputs.subaerial_erosion_bnds(2),n_iterations);
    end

    if isfield(model_inputs,'subglacial_erosion_bnds') && ~isempty(model_inputs.subglacial_erosion_bnds)
        require_bounds(model_inputs,'subglacial_erosion_bnds');
        model_inputs.rand_subglacial_ero = param_rand_gen(model_inputs.subglacial_erosion_bnds(1),model_inputs.subglacial_erosion_bnds(2),n_iterations);
    end

    % Optional inherited / initial nuclide inventories. Bounds are in atoms
    % g^-1 at the model start time
    if isfield(model_inputs,'inheritance10_bnds') && ~isempty(model_inputs.inheritance10_bnds)
        require_bounds(model_inputs,'inheritance10_bnds');
        model_inputs.rand_inheritance10 = param_rand_gen(model_inputs.inheritance10_bnds(1),model_inputs.inheritance10_bnds(2),n_iterations);
    end
    if isfield(model_inputs,'inheritance14_bnds') && ~isempty(model_inputs.inheritance14_bnds)
        require_bounds(model_inputs,'inheritance14_bnds');
        model_inputs.rand_inheritance14 = param_rand_gen(model_inputs.inheritance14_bnds(1),model_inputs.inheritance14_bnds(2),n_iterations);
    end
    if isfield(model_inputs,'inheritance26_bnds') && ~isempty(model_inputs.inheritance26_bnds)
        require_bounds(model_inputs,'inheritance26_bnds');
        model_inputs.rand_inheritance26 = param_rand_gen(model_inputs.inheritance26_bnds(1),model_inputs.inheritance26_bnds(2),n_iterations);
    end

end


function stages = sample_piecewise_stage_bounds(stages,n_iterations)

    for s = 1:numel(stages)

        if isfield(stages(s),'duration_bnds') && ~isempty(stages(s).duration_bnds)
            check_bounds(stages(s).duration_bnds,'stage.duration_bnds');
            stages(s).duration_ka = param_rand_gen(stages(s).duration_bnds(1),stages(s).duration_bnds(2),n_iterations);
        elseif isfield(stages(s),'duration_ka') && ~isempty(stages(s).duration_ka)
            % already supplied as fixed value or scenario array
        else
            error('Each piecewise stage requires duration_ka or duration_bnds.');
        end

        if isfield(stages(s),'rate_bnds') && ~isempty(stages(s).rate_bnds)
            check_bounds(stages(s).rate_bnds,'stage.rate_bnds');
            stages(s).rate_mka = param_rand_gen(stages(s).rate_bnds(1),stages(s).rate_bnds(2),n_iterations);
        end

        if isfield(stages(s),'delta_bnds') && ~isempty(stages(s).delta_bnds)
            check_bounds(stages(s).delta_bnds,'stage.delta_bnds');
            stages(s).delta_m = param_rand_gen(stages(s).delta_bnds(1),stages(s).delta_bnds(2),n_iterations);
        end

    end

end


function check_requested_nuclides(sample_data,model10,model14,model26,label)

    if model10 && ~(isfield(sample_data,'logical_10') && any(sample_data.logical_10))
        error('10Be was requested, but no measured 10Be data are present in %s data.',label);
    end

    if model14 && ~(isfield(sample_data,'logical_14') && any(sample_data.logical_14))
        error('14C was requested, but no measured 14C data are present in %s data.',label);
    end

    if model26 && ~(isfield(sample_data,'logical_26') && any(sample_data.logical_26))
        error('26Al was requested, but no measured 26Al data are present in %s data.',label);
    end

end


function model_data = prepare_model_data(sample_data,model10,model14,model26)

    n_samples = numel(sample_data.s);
    model_data = cell(1,n_samples);

    for a = 1:n_samples

        s = sample_data.s{a};

        if isfield(s,'name')
            model_data{a}.name = s.name;
        else
            model_data{a}.name = sprintf('Sample%d',a);
        end
        if iscell(model_data{a}.name)
            model_data{a}.name = model_data{a}.name{1};
        end
        if isstring(model_data{a}.name)
            model_data{a}.name = char(model_data{a}.name);
        end

        model_data{a}.pp = sample_data.pp;

        % Geometry
        model_data{a}.top_z_cm = s.top_z;
        model_data{a}.bottom_z_cm = s.bottom_z;
        model_data{a}.top_z_gcm2 = s.top_z_gcm2;
        model_data{a}.bottom_z_gcm2 = s.bottom_z_gcm2;

        if isfield(s,'density')
            model_data{a}.density = s.density;
        end

        % Metadata from per-sample fields
        optional_metadata = {'lat','latitude','lon','longitude','elevation','elev', ...
            'site_elevation','site_elevation_m','position','rel_position','pressure','shielding'};

        for mf = 1:numel(optional_metadata)
            if isfield(s,optional_metadata{mf})
                model_data{a}.(optional_metadata{mf}) = s.(optional_metadata{mf});
            end
        end

        % Metadata from top-level vectors, e.g. sample_data.position
        top_level_metadata = {'position','elevation','lat','lon','pressure','shielding'};
        for mf = 1:numel(top_level_metadata)
            f = top_level_metadata{mf};
            if ~isfield(model_data{a},f) && isfield(sample_data,f) && numel(sample_data.(f)) >= a
                this_meta = sample_data.(f);
                model_data{a}.(f) = this_meta(a);
            end
        end

        % Nuclide flags and measured data
        model_data{a}.nuclide10 = 0;
        model_data{a}.nuclide14 = 0;
        model_data{a}.nuclide26 = 0;

        if model10 && isfield(s,'nuclide10') && s.nuclide10 == 1
            model_data{a}.nuclide10 = 1;
            model_data{a}.N10 = s.N10;
            model_data{a}.dN10 = s.dN10;
            model_data{a}.weight10 = s.weight10;
            model_data{a}.sf10 = sample_data.sf1026(a);
            model_data{a}.cp10 = sample_data.cp1026(a);
        end

        if model14 && isfield(s,'nuclide14') && s.nuclide14 == 1
            model_data{a}.nuclide14 = 1;
            model_data{a}.N14 = s.N14;
            model_data{a}.dN14 = s.dN14;
            model_data{a}.weight14 = s.weight14;
            model_data{a}.sf14 = sample_data.sf14(a);
            model_data{a}.cp14 = sample_data.cp14(a);
        end

        if model26 && isfield(s,'nuclide26') && s.nuclide26 == 1
            model_data{a}.nuclide26 = 1;
            model_data{a}.N26 = s.N26;
            model_data{a}.dN26 = s.dN26;
            model_data{a}.weight26 = s.weight26;
            model_data{a}.sf26 = sample_data.sf1026(a);
            model_data{a}.cp26 = sample_data.cp1026(a);
        end

        % Nuclide-specific combined-sample geometry
        geom_fields = { ...
            'top_z_gcm2_10','bottom_z_gcm2_10', ...
            'top_z_gcm2_14','bottom_z_gcm2_14', ...
            'top_z_gcm2_26','bottom_z_gcm2_26'};

        for gf = 1:numel(geom_fields)
            if isfield(s,geom_fields{gf})
                model_data{a}.(geom_fields{gf}) = s.(geom_fields{gf});
            end
        end

    end

end


function tf = has_valid_numeric_field(s,field_name)

    tf = false;
    if isfield(s,field_name) && ~isempty(s.(field_name)) && isnumeric(s.(field_name))
        x = s.(field_name);
        tf = all(isfinite(x(:)));
    end

end


function site_elevation_m = infer_core_site_elevation(core_data)

    % Infer one representative elevation for the core site. Core model data
    % rows can be split by nuclide or combined sample groups, but they should
    % all represent the same site. Use the first available value, preferring
    % elevation fields over relative position fields.

    possible_fields = {'elevation','elev','site_elevation_m','site_elevation','position','rel_position'};
    site_elevation_m = NaN;

    for i = 1:numel(core_data)
        for f = 1:numel(possible_fields)
            this_field = possible_fields{f};
            if isfield(core_data{i},this_field) && ~isempty(core_data{i}.(this_field)) && isnumeric(core_data{i}.(this_field))
                this_value = core_data{i}.(this_field);
                if all(isfinite(this_value(:)))
                    site_elevation_m = this_value(1);
                    return
                end
            end
        end
    end

    if isnan(site_elevation_m)
        error(['Could not infer core-site elevation from input data. ', ...
            'Provide inputsMC.site_elevation_m, or ensure the sample data ', ...
            'contains an elevation or position field in the same datum as ', ...
            'the ice-surface history.']);
    end

end


function sample_positions_m = infer_transect_sample_positions(transect_data)

    % Infer vertical-transect sample positions/elevations from prepared data.
    % For horizontal transects this field will later represent distance.

    n_data = numel(transect_data);
    sample_positions_m = NaN(n_data,1);
    possible_fields = {'position','rel_position','elevation','elev','site_elevation_m','site_elevation'};

    for i = 1:n_data
        for f = 1:numel(possible_fields)
            this_field = possible_fields{f};
            if isfield(transect_data{i},this_field) && ~isempty(transect_data{i}.(this_field)) && isnumeric(transect_data{i}.(this_field))
                this_value = transect_data{i}.(this_field);
                if all(isfinite(this_value(:)))
                    sample_positions_m(i) = this_value(1);
                    break
                end
            end
        end
    end

    if any(isnan(sample_positions_m))
        error(['Could not infer transect sample positions from input data. ', ...
            'Provide inputsMC.sample_positions_m, or ensure the sample data ', ...
            'contains a position/elevation field.']);
    end

end


function out = combine_core_transect_results(core,transect)

    fields = {'N10','N14','N26','1014','1026'};

    for f = 1:numel(fields)

        suffix = fields{f};
        cfield = ['consistent_' suffix];

        if isfield(core,cfield) && isfield(transect,cfield)
            out.(cfield) = logical(core.(cfield)) & logical(transect.(cfield));
        elseif isfield(core,cfield)
            out.(cfield) = logical(core.(cfield));
        elseif isfield(transect,cfield)
            out.(cfield) = logical(transect.(cfield));
        end

        mfield = ['misfit_' suffix];
        if isfield(core,mfield) && isfield(transect,mfield)
            core_misfit = core.(mfield);
            transect_misfit = transect.(mfield);
            out.(mfield) = mean([core_misfit(:),transect_misfit(:)],2,'omitnan')';
        elseif isfield(core,mfield)
            out.(mfield) = core.(mfield);
        elseif isfield(transect,mfield)
            out.(mfield) = transect.(mfield);
        end

    end

    % Formal acceptance fields and fit metrics from add_formal_fit_to_results.m
    accepted_fields = {'10','14','26','1014','1026','all'};
    for f = 1:numel(accepted_fields)
        suffix = accepted_fields{f};
        afield = ['accepted_' suffix];
        if isfield(core,afield) && isfield(transect,afield)
            out.(afield) = logical(core.(afield)) & logical(transect.(afield));
        elseif isfield(core,afield)
            out.(afield) = logical(core.(afield));
        elseif isfield(transect,afield)
            out.(afield) = logical(transect.(afield));
        end
    end

    additive_fields = {'chi2_10','chi2_14','chi2_26','chi2_1014','chi2_1026','chi2_all', ...
                       'logL_10','logL_14','logL_26','logL_1014','logL_1026','logL_all', ...
                       'nobs_10','nobs_14','nobs_26','nobs_1014','nobs_1026','nobs_all'};
    for f = 1:numel(additive_fields)
        field_name = additive_fields{f};
        if isfield(core,field_name) && isfield(transect,field_name)
            out.(field_name) = sum_available_results(core.(field_name),transect.(field_name));
        elseif isfield(core,field_name)
            out.(field_name) = core.(field_name);
        elseif isfield(transect,field_name)
            out.(field_name) = transect.(field_name);
        end
    end

    if isfield(out,'accepted_10'), out.accepted_N10 = out.accepted_10; end
    if isfield(out,'accepted_14'), out.accepted_N14 = out.accepted_14; end
    if isfield(out,'accepted_26'), out.accepted_N26 = out.accepted_26; end

    rchi2_fields = {'rchi2_10','rchi2_14','rchi2_26','rchi2_1014','rchi2_1026','rchi2_all'};
    for f = 1:numel(rchi2_fields)
        field_name = rchi2_fields{f};
        if isfield(core,field_name) && isfield(transect,field_name)
            out.(field_name) = mean([core.(field_name)(:),transect.(field_name)(:)],2,'omitnan')';
        elseif isfield(core,field_name)
            out.(field_name) = core.(field_name);
        elseif isfield(transect,field_name)
            out.(field_name) = transect.(field_name);
        end
    end

    out.source = 'core_and_transect';

end



function out = sum_available_results(a,b)

    vals = [a(:)'; b(:)'];
    all_nan = all(isnan(vals),1);
    vals(isnan(vals)) = 0;
    out = sum(vals,1);
    out(all_nan) = NaN;

end


function MC_results = copy_random_fields(MC_results,model_inputs)

    f = fieldnames(model_inputs);

    for i = 1:numel(f)
        if startsWith(f{i},'rand_')
            MC_results.(f{i}) = model_inputs.(f{i});
        end
    end

end


function n_histories = get_imported_ensemble_size(model_inputs)

    if isfield(model_inputs,'imported_ice_surface')
        source = model_inputs.imported_ice_surface;
    elseif isfield(model_inputs,'ice_surface_history')
        source = model_inputs.ice_surface_history;
    elseif isfield(model_inputs,'ice_surface')
        source = model_inputs.ice_surface;
    else
        error('Imported mode requires imported_ice_surface, ice_surface_history or ice_surface.');
    end

    if iscell(source)
        n_histories = numel(source);
    elseif isstruct(source) && numel(source) > 1
        n_histories = numel(source);
    else
        n_histories = 1;
    end

end


function require_bounds(s,field_name)

    if ~isfield(s,field_name) || isempty(s.(field_name))
        error('%s is required.',field_name);
    end
    check_bounds(s.(field_name),field_name);

end


function check_bounds(bounds,field_name)

    if numel(bounds) ~= 2
        error('%s must be [min max].',field_name);
    end
    if any(isnan(bounds))
        error('%s cannot contain NaN.',field_name);
    end
    if bounds(1) > bounds(2)
        error('%s minimum is greater than maximum.',field_name);
    end

end


function fm_options = infer_fm_options_local(model_inputs)

    fm_options = struct();

    if isfield(model_inputs,'time_dependent_scaling') && ~isempty(model_inputs.time_dependent_scaling)
        fm_options.time_dependent_scaling = logical(model_inputs.time_dependent_scaling);
    else
        fm_options.time_dependent_scaling = false;
    end

    fm_options.time_dependent_cover = true;

    if isfield(model_inputs,'time_dependent_erosion') && ~isempty(model_inputs.time_dependent_erosion)
        fm_options.time_dependent_erosion = logical(model_inputs.time_dependent_erosion);
    else
        fm_options.time_dependent_erosion = false;
    end

    fm_options.use_full_intervals = true;

end


function prod_info = collect_production_rates(sample_data_core,sample_data_transect)

  prod_info = struct();

  if ~isempty(sample_data_core) && isfield(sample_data_core,'production_rates_applied')
      prod_info.core = sample_data_core.production_rates_applied;
  end

  if ~isempty(sample_data_transect) && isfield(sample_data_transect,'production_rates_applied')
      prod_info.transect = sample_data_transect.production_rates_applied;
  end

end
