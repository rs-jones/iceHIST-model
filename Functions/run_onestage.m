%
% out = run_onestage(data_type,sample_data,model_inputs,model_interval,n_iterations,plotfig)
% out = run_onestage(data_type,sample_data_core,sample_data_transect,model_inputs,model_interval,n_iterations,plotfig)
%
% Wrapper for running the one-stage model.
%
% It prepares the measured sample data, generates one shared set of random 
% Monte Carlo parameter arrays, infers forward-model options, and calls the
% relevant one-stage engine(s).
%
% The wrapper can run:
%
%   "core"              bedrock core / depth-profile data only
%   "transect"          surface / transect samples only
%   ["core","transect"] core and transect samples using the same scenarios
%
% For combined core + transect runs, the random scenario arrays are generated
% once and then passed to both onestage_core.m and onestage_transect.m. This
% ensures that a given Monte Carlo row represents the same exposure/burial or
% ice-surface history in both datasets.
%
% The key one-stage model modes are:
%
%   cover_mode = 'constant'
%       One transition between exposure and burial. A constant ice/snow/rock
%       cover depth is applied during the buried interval.
%
%   cover_mode = 'linear_thinning'
%       A simple linear ice-surface history is used to calculate time-varying
%       cover depth. For vertical/elevation transects, cover is calculated as:
%
%           cover depth = max(0, ice surface elevation - sample elevation)
%
%       This mode forces the forward model to use full model-interval
%       resolution.
%
% INPUTS
%
% data_type             "core", "transect", "surface", "core_transect",
%                       "both", or a string array such as ["core","transect"]
%
% sample_data           for core-only or transect-only runs, the structure
%                       produced by get_data_101426.m and get_pars.m
%
% sample_data_core      for combined runs, core/depth-profile data
%
% sample_data_transect  for combined runs, surface/transect data
%
% model_inputs          structure containing model settings and bounds
%
% model_interval        time step in years, normally 1000, 100 or 10
%
% n_iterations          number of Monte Carlo scenarios
%
% plotfig               true/false; if true, live core plots are generated
%
%
% OUTPUT
%
% out                   MC_results-style structure containing copied data,
%                       random scenario arrays, model options, and one or
%                       more of:
%
%                           bestfits_core
%                           bestfits_transect
%                           bestfits_combined
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function out = run_onestage(data_type,sample_data_core,varargin)

  % -----------------------------------------------------------------------
  % Parse requested dataset(s) and input-argument style
  % -----------------------------------------------------------------------

  if nargin < 5
      error('run_onestage has wrong number of inputs.');
  end

  [do_core,do_transect,data_type_label] = parse_data_type(data_type);

  plotfig = false;
  sample_data_transect = [];

  if numel(varargin) == 3 || numel(varargin) == 4

      if do_core && do_transect
          error(['Combined core + transect runs require: ', ...
              'run_onestage(data_type,core_data,transect_data,model_inputs,model_interval,n_iterations,plotfig).']);
      end

      model_inputs = varargin{1};
      model_interval = varargin{2};
      n_iterations = varargin{3};

      if numel(varargin) == 4
          plotfig = varargin{4};
      end

      if do_transect && ~do_core
          sample_data_transect = sample_data_core;
          sample_data_core = [];
      end

  elseif numel(varargin) == 5

      sample_data_transect = varargin{1};
      model_inputs = varargin{2};
      model_interval = varargin{3};
      n_iterations = varargin{4};
      plotfig = varargin{5};

  else

      error('run_onestage has wrong number of inputs.');

  end


  if isempty(plotfig)
      plotfig = false;
  end

  if isempty(model_interval)
      model_interval = 1000;
  end
  if (model_interval ~= 1000 && model_interval ~= 100 && model_interval ~= 10)
      error('model_interval must be 10, 100 or 1000 years!');
  end

  if do_core && isempty(sample_data_core)
      error('Core data were requested but sample_data_core is empty.');
  end

  if do_transect && isempty(sample_data_transect)
      error('Transect data were requested but sample_data_transect is empty.');
  end


  % -----------------------------------------------------------------------
  % Interpret model mode, final state and transect type
  % -----------------------------------------------------------------------

  if ~isfield(model_inputs,'cover_mode') || isempty(model_inputs.cover_mode)
      model_inputs.cover_mode = 'constant';
  end

  cover_mode = normalise_cover_mode(model_inputs.cover_mode);
  model_inputs.cover_mode = cover_mode;


  if ~isfield(model_inputs,'final_state') || isempty(model_inputs.final_state)
      model_inputs.final_state = 'exposed';
  end

  final_state = normalise_final_state(model_inputs.final_state);
  model_inputs.final_state = final_state;


  if ~isfield(model_inputs,'transect_type') || isempty(model_inputs.transect_type)
      model_inputs.transect_type = 'vertical';
  end

  transect_type = normalise_transect_type(model_inputs.transect_type);
  model_inputs.transect_type = transect_type;


  if ~isfield(model_inputs,'consistency_rule') || isempty(model_inputs.consistency_rule)
      % Core consistency is controlled inside onestage_core.m. This field is
      % mainly used by onestage_transect.m, where the default is deliberately
      % stricter because transects are often interpreted as a spatial
      % exposure/burial constraint.
      model_inputs.consistency_rule = 'all';
  end


  % -----------------------------------------------------------------------
  % Check requested nuclides
  % -----------------------------------------------------------------------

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

  data_has_10 = false;
  data_has_14 = false;
  data_has_26 = false;

  if do_core
      data_has_10 = data_has_10 || has_nuclide_data(sample_data_core,'logical_10');
      data_has_14 = data_has_14 || has_nuclide_data(sample_data_core,'logical_14');
      data_has_26 = data_has_26 || has_nuclide_data(sample_data_core,'logical_26');
  end

  if do_transect
      data_has_10 = data_has_10 || has_nuclide_data(sample_data_transect,'logical_10');
      data_has_14 = data_has_14 || has_nuclide_data(sample_data_transect,'logical_14');
      data_has_26 = data_has_26 || has_nuclide_data(sample_data_transect,'logical_26');
  end

  if model10 && ~data_has_10
      error('10Be was requested, but no measured 10Be data are present in the requested dataset(s).');
  end
  if model14 && ~data_has_14
      error('14C was requested, but no measured 14C data are present in the requested dataset(s).');
  end
  if model26 && ~data_has_26
      error('26Al was requested, but no measured 26Al data are present in the requested dataset(s).');
  end


  % -----------------------------------------------------------------------
  % Check mode-specific Monte Carlo bounds
  % -----------------------------------------------------------------------

  if strcmpi(cover_mode,'constant')

      % Constant-cover one-stage histories can be defined in either of two
      % main ways:
      %
      %   start_time_bnds + final_duration_bnds
      %       This is usually the most intuitive option. For final_state =
      %       'exposed', final_duration is exposure duration. For
      %       final_state = 'buried', final_duration is burial duration.
      %
      %   exposure_duration_bnds + burial_duration_bnds
      %       This directly samples both state durations. Total model time is
      %       their sum.
      %
      % The onestage_core.m and onestage_transect.m engines also support
      % start_time_bnds plus just exposure_duration_bnds or burial_duration_bnds.

      has_start = is_valid_bounds_field(model_inputs,'start_time_bnds');
      has_final = is_valid_bounds_field(model_inputs,'final_duration_bnds') || ...
                  is_valid_bounds_field(model_inputs,'final_state_duration_bnds');
      has_exposure = is_valid_bounds_field(model_inputs,'exposure_duration_bnds') || ...
                     is_valid_bounds_field(model_inputs,'expo_duration_bnds');
      has_burial = is_valid_bounds_field(model_inputs,'burial_duration_bnds') || ...
                   is_valid_bounds_field(model_inputs,'buried_duration_bnds');

      valid_constant_definition = ...
          (has_start && has_final) || ...
          (has_exposure && has_burial) || ...
          (has_start && has_exposure) || ...
          (has_start && has_burial);

      if ~valid_constant_definition
          error(['Constant-cover one-stage mode requires either ', ...
              'start_time_bnds + final_duration_bnds, ', ...
              'exposure_duration_bnds + burial_duration_bnds, ', ...
              'or start_time_bnds plus one duration-bounds field.']);
      end

  elseif strcmpi(cover_mode,'linear_thinning')

      if ~is_valid_bounds_field(model_inputs,'start_time_bnds')
          error('cover_mode = linear_thinning requires model_inputs.start_time_bnds in ka BP.');
      end
      if ~is_valid_bounds_field(model_inputs,'thinning_rate_bnds')
          error('cover_mode = linear_thinning requires model_inputs.thinning_rate_bnds in m/ka.');
      end
      if ~is_valid_bounds_field(model_inputs,'thinning_end_bnds')
          error('cover_mode = linear_thinning requires model_inputs.thinning_end_bnds in ka BP.');
      end

      if strcmpi(transect_type,'horizontal')
          error(['Horizontal-transect linear thinning is not implemented yet. ', ...
              'A margin-position history can define exposure timing, but an ', ...
              'additional assumption is needed to convert that to ice/snow cover thickness.']);
      end

  else

      error('cover_mode must be constant or linear_thinning.');

  end


  % -----------------------------------------------------------------------
  % Re-organise measured data for the forward model
  % -----------------------------------------------------------------------
  % Each element of the output cell array is one model datum / measurement 
  % group. Nuclide-specific geometry fields are copied when present so that
  % combined samples can be modelled correctly.

  core_data = [];
  transect_data = [];

  if do_core
      disp('Preparing core data for one-stage model...');
      core_data = prepare_model_data(sample_data_core,model10,model14,model26);
  end

  if do_transect
      disp('Preparing transect data for one-stage model...');
      transect_data = prepare_model_data(sample_data_transect,model10,model14,model26);
  end


  % -----------------------------------------------------------------------
  % Determine random model parameters
  % -----------------------------------------------------------------------

  out = struct();

  if do_core
      out.core_data = core_data;
      out.sample_data_core = sample_data_core;
  end

  if do_transect
      out.transect_data = transect_data;
      out.sample_data_transect = sample_data_transect;
  end

  % Fixed physical densities used to convert snow/ice cover and erosion
  % inputs. These match the reference model.
  out.density_snow = 0.27;  % g cm^-3
  out.density_ice = 0.917;  % g cm^-3

  % Rock density used for converting erosion rates from mm/ka to
  % g cm^-2 yr^-1. A user-supplied model_inputs.rock_density overrides the
  % value inferred from sample densities.
  out.rock_density = infer_rock_density(model_inputs,sample_data_core,sample_data_transect,do_core,do_transect);

  % Store user-facing settings and metadata
  out.model_type = 'onestage';

  % Preserve production-rate provenance from get_pars.m, including any user
  % overrides. Compact save mode may strip heavy pp structures, so keep this
  % lightweight metadata at top level.
  out.production_rates_applied = collect_production_rates(sample_data_core,sample_data_transect);
  out.data_type = data_type_label;
  out.run_core = do_core;
  out.run_transect = do_transect;
  out.cover_mode = cover_mode;
  out.final_state = final_state;
  out.transect_type = transect_type;
  out.consistency_rule = model_inputs.consistency_rule;
  out.nuclides_modelled = requested_nuclides;
  out.model_interval = model_interval;
  out.MC_iterations = n_iterations;

  % Carry through any fixed physical/geometry settings used by the engines
  out.cover_type = get_optional_field(model_inputs,'cover_type','ice');
  out.final_ice_surface_m = get_optional_field(model_inputs,'final_ice_surface_m',0);

  if isfield(model_inputs,'site_elevation') && ~isempty(model_inputs.site_elevation)
      out.site_elevation = model_inputs.site_elevation;
  end
  if isfield(model_inputs,'site_elevation_m') && ~isempty(model_inputs.site_elevation_m)
      out.site_elevation_m = model_inputs.site_elevation_m;
  end

  if isfield(model_inputs,'initial_ice_surface_m') && ~isempty(model_inputs.initial_ice_surface_m)
      out.initial_ice_surface_m = model_inputs.initial_ice_surface_m;
  end

  if isfield(model_inputs,'cover_depth_m') && ~isempty(model_inputs.cover_depth_m)
      out.cover_depth_m = model_inputs.cover_depth_m;
  elseif isfield(model_inputs,'ice_cover_depth_m') && ~isempty(model_inputs.ice_cover_depth_m)
      out.cover_depth_m = model_inputs.ice_cover_depth_m;
  end

  if isfield(model_inputs,'sample_positions_m') && ~isempty(model_inputs.sample_positions_m)
      out.sample_positions_m = model_inputs.sample_positions_m;
  end

  if isfield(model_inputs,'sample_elevations_m') && ~isempty(model_inputs.sample_elevations_m)
      out.sample_elevations_m = model_inputs.sample_elevations_m;
  end

  if isfield(model_inputs,'sample_height_m') && ~isempty(model_inputs.sample_height_m)
      out.sample_height_m = model_inputs.sample_height_m;
  end

  if isfield(model_inputs,'erratic_height_m') && ~isempty(model_inputs.erratic_height_m)
      out.erratic_height_m = model_inputs.erratic_height_m;
  end


  % -----------------------------------------------------------------------
  % Random arrays: timings and durations
  % -----------------------------------------------------------------------
  % These arrays are generated once, then passed to both core and transect
  % engines if both datasets are requested.

  if is_valid_bounds_field(model_inputs,'start_time_bnds')
      out.start_time_bnds = model_inputs.start_time_bnds;
      out.rand_start_t = param_rand_gen( ...
          model_inputs.start_time_bnds(1), ...
          model_inputs.start_time_bnds(2), ...
          n_iterations);
  end

  if is_valid_bounds_field(model_inputs,'final_duration_bnds')
      out.final_duration_bnds = model_inputs.final_duration_bnds;
      out.rand_final_duration = param_rand_gen( ...
          model_inputs.final_duration_bnds(1), ...
          model_inputs.final_duration_bnds(2), ...
          n_iterations);
  elseif is_valid_bounds_field(model_inputs,'final_state_duration_bnds')
      out.final_duration_bnds = model_inputs.final_state_duration_bnds;
      out.rand_final_duration = param_rand_gen( ...
          model_inputs.final_state_duration_bnds(1), ...
          model_inputs.final_state_duration_bnds(2), ...
          n_iterations);
  end

  if is_valid_bounds_field(model_inputs,'exposure_duration_bnds')
      out.exposure_duration_bnds = model_inputs.exposure_duration_bnds;
      out.rand_exposure_duration = param_rand_gen( ...
          model_inputs.exposure_duration_bnds(1), ...
          model_inputs.exposure_duration_bnds(2), ...
          n_iterations);
  elseif is_valid_bounds_field(model_inputs,'expo_duration_bnds')
      out.exposure_duration_bnds = model_inputs.expo_duration_bnds;
      out.rand_exposure_duration = param_rand_gen( ...
          model_inputs.expo_duration_bnds(1), ...
          model_inputs.expo_duration_bnds(2), ...
          n_iterations);
  end

  if is_valid_bounds_field(model_inputs,'burial_duration_bnds')
      out.burial_duration_bnds = model_inputs.burial_duration_bnds;
      out.rand_burial_duration = param_rand_gen( ...
          model_inputs.burial_duration_bnds(1), ...
          model_inputs.burial_duration_bnds(2), ...
          n_iterations);
  elseif is_valid_bounds_field(model_inputs,'buried_duration_bnds')
      out.burial_duration_bnds = model_inputs.buried_duration_bnds;
      out.rand_burial_duration = param_rand_gen( ...
          model_inputs.buried_duration_bnds(1), ...
          model_inputs.buried_duration_bnds(2), ...
          n_iterations);
  end


  % -----------------------------------------------------------------------
  % Random arrays: cover, snow, erosion and linear thinning
  % -----------------------------------------------------------------------

  % Constant cover depth during buried intervals, in m. If no bounds or fixed
  % cover_depth_m are supplied, onestage_core.m / onestage_transect.m default
  % to 250 m ice. This parameter is only generated for constant-cover mode;
  % linear-thinning mode derives cover from the ice-surface history.
  if strcmpi(cover_mode,'constant')

      if is_valid_bounds_field(model_inputs,'cover_depth_bnds')
          out.cover_depth_bnds = model_inputs.cover_depth_bnds;
          out.rand_cover_depth = param_rand_gen( ...
              model_inputs.cover_depth_bnds(1), ...
              model_inputs.cover_depth_bnds(2), ...
              n_iterations);
      elseif is_valid_bounds_field(model_inputs,'ice_cover_depth_bnds')
          out.cover_depth_bnds = model_inputs.ice_cover_depth_bnds;
          out.rand_cover_depth = param_rand_gen( ...
              model_inputs.ice_cover_depth_bnds(1), ...
              model_inputs.ice_cover_depth_bnds(2), ...
              n_iterations);
      elseif is_valid_bounds_field(model_inputs,'burial_cover_depth_bnds')
          out.cover_depth_bnds = model_inputs.burial_cover_depth_bnds;
          out.rand_cover_depth = param_rand_gen( ...
              model_inputs.burial_cover_depth_bnds(1), ...
              model_inputs.burial_cover_depth_bnds(2), ...
              n_iterations);
      end

  end


  % Optional snow depth during exposed intervals, in m
  if is_valid_bounds_field(model_inputs,'snow_depth_bnds')
      out.snow_depth_bnds = model_inputs.snow_depth_bnds;
      out.rand_snow_depth = param_rand_gen( ...
          model_inputs.snow_depth_bnds(1), ...
          model_inputs.snow_depth_bnds(2), ...
          n_iterations);
  end

  % Optional erosion bounds. These remain in user-facing units (mm/ka) here.
  % The model engines convert them to g cm^-2 yr^-1 before calling the forward
  % model.
  if is_valid_bounds_field(model_inputs,'subaerial_erosion_bnds')
      out.subaerial_erosion_bnds = model_inputs.subaerial_erosion_bnds;
      out.rand_subaerial_ero = param_rand_gen( ...
          model_inputs.subaerial_erosion_bnds(1), ...
          model_inputs.subaerial_erosion_bnds(2), ...
          n_iterations);
  end

  if is_valid_bounds_field(model_inputs,'subglacial_erosion_bnds')
      out.subglacial_erosion_bnds = model_inputs.subglacial_erosion_bnds;
      out.rand_subglacial_ero = param_rand_gen( ...
          model_inputs.subglacial_erosion_bnds(1), ...
          model_inputs.subglacial_erosion_bnds(2), ...
          n_iterations);
  end


  % Optional inherited / initial nuclide inventories. Bounds are in atoms g^-1
  % at the model start time; the forward model decays them to the present.
  if is_valid_bounds_field(model_inputs,'inheritance10_bnds')
      out.inheritance10_bnds = model_inputs.inheritance10_bnds;
      out.rand_inheritance10 = param_rand_gen(model_inputs.inheritance10_bnds(1),model_inputs.inheritance10_bnds(2),n_iterations);
  end
  if is_valid_bounds_field(model_inputs,'inheritance14_bnds')
      out.inheritance14_bnds = model_inputs.inheritance14_bnds;
      out.rand_inheritance14 = param_rand_gen(model_inputs.inheritance14_bnds(1),model_inputs.inheritance14_bnds(2),n_iterations);
  end
  if is_valid_bounds_field(model_inputs,'inheritance26_bnds')
      out.inheritance26_bnds = model_inputs.inheritance26_bnds;
      out.rand_inheritance26 = param_rand_gen(model_inputs.inheritance26_bnds(1),model_inputs.inheritance26_bnds(2),n_iterations);
  end

  % Linear-thinning parameters. These are only generated for
  % cover_mode = 'linear_thinning'. The front-end scripts may still contain
  % thinning bounds while the user is running constant-cover mode, but those
  % inactive settings should not appear as empty histogram panels or saved
  % random arrays.
  if strcmpi(cover_mode,'linear_thinning')

      if is_valid_bounds_field(model_inputs,'thinning_rate_bnds')
          out.thinning_rate_bnds = model_inputs.thinning_rate_bnds;
          out.rand_thinning_rate = param_rand_gen( ...
              model_inputs.thinning_rate_bnds(1), ...
              model_inputs.thinning_rate_bnds(2), ...
              n_iterations);
      end

      if is_valid_bounds_field(model_inputs,'thinning_end_bnds')
          out.thinning_end_bnds = model_inputs.thinning_end_bnds;
          out.rand_thinning_end = param_rand_gen( ...
              model_inputs.thinning_end_bnds(1), ...
              model_inputs.thinning_end_bnds(2), ...
              n_iterations);
      end

      if is_valid_bounds_field(model_inputs,'initial_ice_surface_bnds')
          out.initial_ice_surface_bnds = model_inputs.initial_ice_surface_bnds;
          out.rand_initial_ice_surface = param_rand_gen( ...
              model_inputs.initial_ice_surface_bnds(1), ...
              model_inputs.initial_ice_surface_bnds(2), ...
              n_iterations);
      end

  end



  % -----------------------------------------------------------------------
  % Forward-model options
  % -----------------------------------------------------------------------

  if isfield(model_inputs,'time_dependent_scaling') && ~isempty(model_inputs.time_dependent_scaling)
      out.time_dependent_scaling = logical(model_inputs.time_dependent_scaling);
  else
      out.time_dependent_scaling = false;
  end

  % Full-resolution intervals are required for true time-varying cover. The
  % linear-thinning mode always uses time-varying cover; constant-cover mode
  % can normally use reduced intervals unless time-dependent scaling is on.
  out.time_dependent_cover = strcmpi(cover_mode,'linear_thinning');
  out.time_dependent_erosion = false;

  if exist('infer_fm_options','file') == 2
      out.fm_options = infer_fm_options(out);
  else
      out.fm_options = infer_fm_options_local(out);
  end

  % Ensure the inferred options respect the cover mode
  if out.time_dependent_cover
      out.fm_options.time_dependent_cover = true;
      out.fm_options.use_full_intervals = true;
  end

  % Copy formal-fit and inherited-inventory settings into the structure passed
  % to the model engines
  model_options_to_copy = {'acceptance_mode','sigma_level','combine_mode', ...
      'chi2_threshold','reduced_chi2_threshold','logL_threshold', ...
      'n_effective_params','initial_inventory_mode','fit_options'};

  for ff = 1:numel(model_options_to_copy)
      f = model_options_to_copy{ff};
      if isfield(model_inputs,f) && ~isempty(model_inputs.(f))
          out.(f) = model_inputs.(f);
      end
  end


  % -----------------------------------------------------------------------
  % Plot measured concentrations, if requested
  % -----------------------------------------------------------------------

  core_fig = [];
  transect_fig = [];

  if plotfig && do_core
      core_fig = plot_core_concs(sample_data_core,1);
      drawnow
  end

  if plotfig && do_transect
      transect_fig = true;
  end


  % -----------------------------------------------------------------------
  % Run one-stage model engines
  % -----------------------------------------------------------------------

  if do_core

      core_inputs = out;
      out.bestfits_core = onestage_core(core_data,core_inputs,model_interval,n_iterations,core_fig);
      disp('One-stage core model complete.');

  end

  if do_transect

      transect_inputs = out;
      out.bestfits_transect = onestage_transect(transect_data,transect_inputs,model_interval,n_iterations,transect_fig);
      disp('One-stage transect model complete.');

  end

  if do_core && do_transect

      out.bestfits_combined = combine_core_transect(out.bestfits_core,out.bestfits_transect,n_iterations);
      out.bestfits_combined = recompute_combined_mc_formal_fit( ...
          out.bestfits_combined,out.bestfits_core,out.bestfits_transect, ...
          core_data,transect_data,model_inputs);
      disp('Combined core + transect consistency fields calculated.');

  end

  % MC result summaries
  out = summarise_mc_results(out);

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%% Local functions %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [do_core,do_transect,label] = parse_data_type(data_type)

    dt = string(data_type);
    dt = lower(strtrim(dt));

    do_core = false;
    do_transect = false;

    for i = 1:numel(dt)

        this_dt = dt(i);
        this_dt = replace(this_dt,"-","_");
        this_dt = replace(this_dt," ","_");

        if any(strcmp(this_dt,["both","all","core_transect","core+transect","core_and_transect","core_surface","core+surface"]))
            do_core = true;
            do_transect = true;
        end

        if contains(this_dt,"core")
            do_core = true;
        end

        if contains(this_dt,"transect") || contains(this_dt,"surface")
            do_transect = true;
        end

        if strcmp(this_dt,"core")
            do_core = true;
        elseif strcmp(this_dt,"transect") || strcmp(this_dt,"surface")
            do_transect = true;
        end

    end

    if ~do_core && ~do_transect
        error('data_type must include core and/or transect/surface.');
    end

    if do_core && do_transect
        label = 'core_transect';
    elseif do_core
        label = 'core';
    else
        label = 'transect';
    end

end


function tf = has_nuclide_data(sample_data,logical_field)

    tf = isfield(sample_data,logical_field) && any(sample_data.(logical_field));

end


function data_out = prepare_model_data(sample_data,model10,model14,model26)

    if ~isfield(sample_data,'s') || isempty(sample_data.s)
        error('sample_data must contain a non-empty .s cell array.');
    end

    n_samples = numel(sample_data.s);
    data_out = cell(1,n_samples);

    for a = 1:n_samples

        data_out{a}.name = sample_data.s{a}.name;
        if iscell(data_out{a}.name)
            data_out{a}.name = data_out{a}.name{1};
        end
        if isstring(data_out{a}.name)
            data_out{a}.name = char(data_out{a}.name);
        end

        % Generic metadata and geometry
        if isfield(sample_data,'cover')
            data_out{a}.cover = sample_data.cover;
        end

        data_out{a}.pp = sample_data.pp;

        if isfield(sample_data.s{a},'top_z_cm')
            data_out{a}.top_z_cm = sample_data.s{a}.top_z_cm;
        elseif isfield(sample_data.s{a},'top_z')
            data_out{a}.top_z_cm = sample_data.s{a}.top_z;
        end

        if isfield(sample_data.s{a},'bottom_z_cm')
            data_out{a}.bottom_z_cm = sample_data.s{a}.bottom_z_cm;
        elseif isfield(sample_data.s{a},'bottom_z')
            data_out{a}.bottom_z_cm = sample_data.s{a}.bottom_z;
        end

        if isfield(sample_data.s{a},'top_z_gcm2')
            data_out{a}.top_z_gcm2 = sample_data.s{a}.top_z_gcm2;
        elseif isfield(data_out{a},'top_z_cm') && isfield(sample_data.s{a},'density')
            data_out{a}.top_z_gcm2 = data_out{a}.top_z_cm .* sample_data.s{a}.density;
        else
            error('Sample %d is missing top_z_gcm2 or top_z + density.',a);
        end

        if isfield(sample_data.s{a},'bottom_z_gcm2')
            data_out{a}.bottom_z_gcm2 = sample_data.s{a}.bottom_z_gcm2;
        elseif isfield(data_out{a},'bottom_z_cm') && isfield(sample_data.s{a},'density')
            data_out{a}.bottom_z_gcm2 = data_out{a}.bottom_z_cm .* sample_data.s{a}.density;
        else
            error('Sample %d is missing bottom_z_gcm2 or bottom_z + density.',a);
        end

        if isfield(sample_data.s{a},'density')
            data_out{a}.density = sample_data.s{a}.density;
        end

        % Optional metadata used by transect and ice-surface-history
        % calculations. "position" is deliberately copied because, for
        % vertical transects, it usually represents height/elevation relative
        % to the modern ice surface; for horizontal transects, it
        % represents distance from the modern terminus.
        optional_metadata = {'lat','latitude','lon','longitude','elevation','elev', ...
            'site_elevation','site_elevation_m','position','rel_position','pressure','shielding'};

        for mf = 1:numel(optional_metadata)

            this_field = optional_metadata{mf};

            % First look inside sample_data.s{a}. This is the preferred
            % location for per-sample metadata when available.
            if isfield(sample_data.s{a},this_field)
                data_out{a}.(this_field) = sample_data.s{a}.(this_field);

            % Then look for top-level vectors such as sample_data.position.
            % get_data_101426 currently stores the input "position" column at
            % this top level, aligned with the sorted/merged model rows. This
            % is essential for transect runs, where position may represent
            % elevation above the modern ice surface or distance from the
            % modern terminus.
            elseif isfield(sample_data,this_field)
                this_value = get_indexed_top_level_value(sample_data.(this_field),a);
                if ~isempty(this_value)
                    data_out{a}.(this_field) = this_value;
                end
            end

        end

        data_out{a}.nuclide10 = 0;
        data_out{a}.nuclide14 = 0;
        data_out{a}.nuclide26 = 0;

        if model10 && isfield(sample_data.s{a},'nuclide10') && sample_data.s{a}.nuclide10 == 1
            data_out{a}.nuclide10 = 1;
            data_out{a}.N10 = sample_data.s{a}.N10;
            data_out{a}.dN10 = sample_data.s{a}.dN10;
            data_out{a}.weight10 = sample_data.s{a}.weight10;
            data_out{a}.sf10 = sample_data.sf1026(a);
            data_out{a}.cp10 = sample_data.cp1026(a);
        end

        if model14 && isfield(sample_data.s{a},'nuclide14') && sample_data.s{a}.nuclide14 == 1
            data_out{a}.nuclide14 = 1;
            data_out{a}.N14 = sample_data.s{a}.N14;
            data_out{a}.dN14 = sample_data.s{a}.dN14;
            data_out{a}.weight14 = sample_data.s{a}.weight14;
            data_out{a}.sf14 = sample_data.sf14(a);
            data_out{a}.cp14 = sample_data.cp14(a);
        end

        if model26 && isfield(sample_data.s{a},'nuclide26') && sample_data.s{a}.nuclide26 == 1
            data_out{a}.nuclide26 = 1;
            data_out{a}.N26 = sample_data.s{a}.N26;
            data_out{a}.dN26 = sample_data.s{a}.dN26;
            data_out{a}.weight26 = sample_data.s{a}.weight26;
            data_out{a}.sf26 = sample_data.sf1026(a);
            data_out{a}.cp26 = sample_data.cp1026(a);
        end

        geom_fields = { ...
            'top_z_10','bottom_z_10','density_10','top_z_gcm2_10','bottom_z_gcm2_10','piece_names_10', ...
            'top_z_14','bottom_z_14','density_14','top_z_gcm2_14','bottom_z_gcm2_14','piece_names_14', ...
            'top_z_26','bottom_z_26','density_26','top_z_gcm2_26','bottom_z_gcm2_26','piece_names_26'};

        for gf = 1:numel(geom_fields)
            if isfield(sample_data.s{a},geom_fields{gf})
                data_out{a}.(geom_fields{gf}) = sample_data.s{a}.(geom_fields{gf});
            end
        end

    end

end


function value = get_indexed_top_level_value(values,index)

    % Return one element from a top-level metadata vector/cell array.
    % Empty output means the field was present but could not be indexed for
    % this sample.

    value = [];

    if isempty(values)
        return
    end

    if isnumeric(values) || islogical(values)
        if isscalar(values)
            value = values;
        elseif numel(values) >= index
            value = values(index);
        end

    elseif iscell(values)
        if isscalar(values)
            value = values{1};
        elseif numel(values) >= index
            value = values{index};
        end

    elseif isstring(values)
        if isscalar(values)
            value = char(values);
        elseif numel(values) >= index
            value = char(values(index));
        end

    elseif ischar(values)
        value = values;
    end

end


function rock_density = infer_rock_density(model_inputs,sample_data_core,sample_data_transect,do_core,do_transect)

    if isfield(model_inputs,'rock_density') && ~isempty(model_inputs.rock_density)
        rock_density = model_inputs.rock_density;
        return
    elseif isfield(model_inputs,'density_rock') && ~isempty(model_inputs.density_rock)
        rock_density = model_inputs.density_rock;
        return
    end

    dens_vals = [];

    if do_core && isfield(sample_data_core,'s')
        dens_vals = [dens_vals collect_densities(sample_data_core)];
    end

    if do_transect && isfield(sample_data_transect,'s')
        dens_vals = [dens_vals collect_densities(sample_data_transect)];
    end

    rock_density = mean(dens_vals,'omitnan');

    if isnan(rock_density)
        rock_density = 2.7;
    end

end


function dens_vals = collect_densities(sample_data)

    dens_vals = NaN(1,numel(sample_data.s));

    for a = 1:numel(sample_data.s)
        if isfield(sample_data.s{a},'density')
            dens_vals(a) = mean(sample_data.s{a}.density,'omitnan');
        end
    end

end


function combined = combine_core_transect(core_fit,transect_fit,n_iterations)

    % Combined fields require a scenario to be acceptable in each dataset that
    % has the relevant nuclide. If a nuclide is present in only one dataset,
    % the available dataset controls that combined field. This allows, for
    % example, 26Al core data to be combined with 10Be-only surface samples
    % without making every 26Al combined scenario automatically false.

    combined = struct();

    combined.model_type = 'onestage';
    combined.data_type = 'core_transect';
    combined.rule = 'available datasets must be consistent';

    combined.core_has_N10 = result_has_nuclide(core_fit,'predN_10');
    combined.core_has_N14 = result_has_nuclide(core_fit,'predN_14');
    combined.core_has_N26 = result_has_nuclide(core_fit,'predN_26');

    combined.transect_has_N10 = result_has_nuclide(transect_fit,'predN_10');
    combined.transect_has_N14 = result_has_nuclide(transect_fit,'predN_14');
    combined.transect_has_N26 = result_has_nuclide(transect_fit,'predN_26');

    combined.consistent_N10 = combine_consistency( ...
        get_result_field(core_fit,'consistent_N10',n_iterations,false), combined.core_has_N10, ...
        get_result_field(transect_fit,'consistent_N10',n_iterations,false), combined.transect_has_N10);

    combined.consistent_N14 = combine_consistency( ...
        get_result_field(core_fit,'consistent_N14',n_iterations,false), combined.core_has_N14, ...
        get_result_field(transect_fit,'consistent_N14',n_iterations,false), combined.transect_has_N14);

    combined.consistent_N26 = combine_consistency( ...
        get_result_field(core_fit,'consistent_N26',n_iterations,false), combined.core_has_N26, ...
        get_result_field(transect_fit,'consistent_N26',n_iterations,false), combined.transect_has_N26);

    combined.consistent_1014 = combined.consistent_N10 & combined.consistent_N14;
    combined.consistent_1026 = combined.consistent_N10 & combined.consistent_N26;


    % Formal acceptance fields from add_formal_fit_to_results.m
    combined.accepted_10 = combine_consistency( ...
        get_result_field(core_fit,'accepted_10',n_iterations,false), combined.core_has_N10, ...
        get_result_field(transect_fit,'accepted_10',n_iterations,false), combined.transect_has_N10);

    combined.accepted_14 = combine_consistency( ...
        get_result_field(core_fit,'accepted_14',n_iterations,false), combined.core_has_N14, ...
        get_result_field(transect_fit,'accepted_14',n_iterations,false), combined.transect_has_N14);

    combined.accepted_26 = combine_consistency( ...
        get_result_field(core_fit,'accepted_26',n_iterations,false), combined.core_has_N26, ...
        get_result_field(transect_fit,'accepted_26',n_iterations,false), combined.transect_has_N26);

    combined.accepted_1014 = combined.accepted_10 & combined.accepted_14;
    combined.accepted_1026 = combined.accepted_10 & combined.accepted_26;

    combined.accepted_N10 = combined.accepted_10;
    combined.accepted_N14 = combined.accepted_14;
    combined.accepted_N26 = combined.accepted_26;

    combined.accepted_all = combine_consistency( ...
        get_result_field(core_fit,'accepted_all',n_iterations,false), true, ...
        get_result_field(transect_fit,'accepted_all',n_iterations,false), true);

    misfit_fields = {'misfit_10','misfit_14','misfit_26','misfit_1014','misfit_1026', ...
                     'misfit_1014ratio','misfit_1026ratio', ...
                     'rChi2_10','rChi2_14','rChi2_26','rChi2_1014','rChi2_1026', ...
                     'rChi2_1014ratio','rChi2_1026ratio'};

    for f = 1:numel(misfit_fields)
        field_name = misfit_fields{f};
        combined.(field_name) = mean_available_results( ...
            get_result_field(core_fit,field_name,n_iterations,NaN), ...
            get_result_field(transect_fit,field_name,n_iterations,NaN));
    end

    % Formal fit metrics. Chi-square, log-likelihood and observation counts
    % are additive across independent datasets; reduced chi-square values are
    % averaged for a compact diagnostic.
    additive_fields = {'chi2_10','chi2_14','chi2_26','chi2_1014','chi2_1026','chi2_all', ...
                       'logL_10','logL_14','logL_26','logL_1014','logL_1026','logL_all', ...
                       'nobs_10','nobs_14','nobs_26','nobs_1014','nobs_1026','nobs_all'};
    for f = 1:numel(additive_fields)
        field_name = additive_fields{f};
        combined.(field_name) = sum_available_results( ...
            get_result_field(core_fit,field_name,n_iterations,NaN), ...
            get_result_field(transect_fit,field_name,n_iterations,NaN));
    end

    rchi2_fields = {'rchi2_10','rchi2_14','rchi2_26','rchi2_1014','rchi2_1026','rchi2_all'};
    for f = 1:numel(rchi2_fields)
        field_name = rchi2_fields{f};
        combined.(field_name) = mean_available_results( ...
            get_result_field(core_fit,field_name,n_iterations,NaN), ...
            get_result_field(transect_fit,field_name,n_iterations,NaN));
    end

end


function tf = result_has_nuclide(result_struct,pred_field)

    tf = isfield(result_struct,pred_field) && any(~isnan(result_struct.(pred_field)(:)));

end


function out = combine_consistency(core_field,core_has,transect_field,transect_has)

    if core_has && transect_has
        out = logical(core_field(:)') & logical(transect_field(:)');
    elseif core_has
        out = logical(core_field(:)');
    elseif transect_has
        out = logical(transect_field(:)');
    else
        out = false(size(core_field(:)'));
    end

end


function value = get_result_field(result_struct,field_name,n_iterations,default_value)

    if isfield(result_struct,field_name) && ~isempty(result_struct.(field_name))
        value = result_struct.(field_name);
        value = value(:)';
    else
        value = repmat(default_value,1,n_iterations);
    end

end


function out = mean_available_results(a,b)

    vals = [a(:)'; b(:)'];
    out = mean(vals,1,'omitnan');

end


function out = sum_available_results(a,b)

    vals = [a(:)'; b(:)'];
    all_nan = all(isnan(vals),1);
    vals(isnan(vals)) = 0;
    out = sum(vals,1);
    out(all_nan) = NaN;

end


function mode = normalise_cover_mode(mode)

    if isstring(mode)
        mode = char(mode);
    elseif iscell(mode)
        mode = mode{1};
    end

    mode = lower(strtrim(mode));

    if strcmp(mode,'linear') || strcmp(mode,'linear-thinning') || strcmp(mode,'linear thinning')
        mode = 'linear_thinning';
    elseif strcmp(mode,'constant_cover') || strcmp(mode,'constant-cover')
        mode = 'constant';
    end

    if ~strcmp(mode,'constant') && ~strcmp(mode,'linear_thinning')
        error('cover_mode must be constant or linear_thinning.');
    end

end


function state = normalise_final_state(state)

    if isstring(state)
        state = char(state);
    elseif iscell(state)
        state = state{1};
    end

    state = lower(strtrim(state));

    if strcmp(state,'exposure')
        state = 'exposed';
    elseif strcmp(state,'burial')
        state = 'buried';
    end

    if ~strcmp(state,'exposed') && ~strcmp(state,'buried')
        error('final_state must be exposed or buried.');
    end

end


function transect_type = normalise_transect_type(transect_type)

    if isstring(transect_type)
        transect_type = char(transect_type);
    elseif iscell(transect_type)
        transect_type = transect_type{1};
    end

    transect_type = lower(strtrim(transect_type));

    if strcmp(transect_type,'elevation') || strcmp(transect_type,'elevational') || ...
            strcmp(transect_type,'altitude') || strcmp(transect_type,'vertical_transect')
        transect_type = 'vertical';
    elseif strcmp(transect_type,'distance') || strcmp(transect_type,'margin') || ...
            strcmp(transect_type,'terminus') || strcmp(transect_type,'horizontal_transect')
        transect_type = 'horizontal';
    end

    if ~strcmp(transect_type,'vertical') && ~strcmp(transect_type,'horizontal')
        error('transect_type must be vertical or horizontal.');
    end

end


function tf = is_valid_bounds_field(s,field_name)

    tf = isfield(s,field_name) && ~isempty(s.(field_name));

    if tf
        check_bounds(s.(field_name),field_name);
    end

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


function value = get_optional_field(s,field_name,default_value)

    value = default_value;

    if isfield(s,field_name) && ~isempty(s.(field_name))
        value = s.(field_name);
    end

end


function fm_options = infer_fm_options_local(model_inputs)

  % Local fallback for the shared infer_fm_options.m helper.
  %
  % Reduced exposure/burial intervals are safe for constant cover and
  % constant erosion rates. Full model-interval resolution is needed when
  % time-dependent scaling is enabled or when time-varying cover/erosion
  % histories are supplied.

  fm_options = struct();

  if isfield(model_inputs,'time_dependent_scaling') && ~isempty(model_inputs.time_dependent_scaling)
      fm_options.time_dependent_scaling = logical(model_inputs.time_dependent_scaling);
  else
      fm_options.time_dependent_scaling = false;
  end

  if isfield(model_inputs,'time_dependent_cover') && ~isempty(model_inputs.time_dependent_cover)
      fm_options.time_dependent_cover = logical(model_inputs.time_dependent_cover);
  else
      fm_options.time_dependent_cover = false;
  end

  if isfield(model_inputs,'time_dependent_erosion') && ~isempty(model_inputs.time_dependent_erosion)
      fm_options.time_dependent_erosion = logical(model_inputs.time_dependent_erosion);
  else
      fm_options.time_dependent_erosion = false;
  end

  fm_options.use_full_intervals = ...
      fm_options.time_dependent_scaling || ...
      fm_options.time_dependent_cover || ...
      fm_options.time_dependent_erosion;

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
