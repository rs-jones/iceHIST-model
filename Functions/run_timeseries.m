%
% out = run_timeseries(data_type,sample_data,driver,model_inputs,model_interval,n_iterations,plotfig)
% out = run_timeseries(data_type,sample_data_core,sample_data_transect,driver,model_inputs,model_interval,n_iterations,plotfig)
%
% Wrapper for running the time-series exposure/burial model.
%
% The wrapper can run:
%
%   "core"              bedrock core / depth-profile data only
%   "transect"          surface / transect samples only
%   ["core","transect"] core and transect samples using the same scenarios
%
% For combined core + transect runs, the random threshold/start-time arrays
% are generated once and then passed to both timeseries_core.m and
% timeseries_transect.m. This ensures that Monte Carlo row n represents the
% same time-series scenario in both datasets.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function out = run_timeseries(data_type,sample_data_core,varargin)

  % -----------------------------------------------------------------------
  % Parse requested dataset(s) and input-argument style
  % -----------------------------------------------------------------------

  if nargin < 6
      error('run_timeseries has wrong number of inputs.');
  end

  [do_core,do_transect,data_type_label] = parse_data_type(data_type);

  sample_data_transect = [];
  plotfig = false;

  if do_core && do_transect

      % Combined call style:
      %
      %   run_timeseries(["core","transect"],core_data,transect_data,driver,inputsMC,...)

      if numel(varargin) < 5 || numel(varargin) > 6
          error(['Combined core + transect runs require: ', ...
              'run_timeseries(data_type,core_data,transect_data,driver,model_inputs,model_interval,n_iterations,plotfig).']);
      end

      sample_data_transect = varargin{1};
      driver = varargin{2};
      model_inputs = varargin{3};
      model_interval = varargin{4};
      n_iterations = varargin{5};

      if numel(varargin) == 6
          plotfig = varargin{6};
      end

  else

      % Core-only or transect-only call style:
      %
      %   run_timeseries("core",core_data,driver,inputsMC,model_interval,n_iterations,plotfig)
      %   run_timeseries("transect",transect_data,driver,inputsMC,model_interval,n_iterations,plotfig)

      if numel(varargin) < 4 || numel(varargin) > 5
          error('run_timeseries has wrong number of inputs for a core-only or transect-only run.');
      end

      driver = varargin{1};
      model_inputs = varargin{2};
      model_interval = varargin{3};
      n_iterations = varargin{4};

      if numel(varargin) == 5
          plotfig = varargin{5};
      end

      if do_transect && ~do_core
          sample_data_transect = sample_data_core;
          sample_data_core = [];
      end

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
  % Check and standardise time-series driver
  % -----------------------------------------------------------------------

  % Allow the user to pass either a driver structure containing time_series
  % or the time_series structure itself.
  if isstruct(driver) && isfield(driver,'data') && ~isfield(driver,'time_series')
      tmp_driver.time_series = driver;
      driver = tmp_driver;
  end

  if ~isstruct(driver) || ~isfield(driver,'time_series')
      error('driver must contain driver.time_series.');
  end

  % data_use controls whether values above or below the threshold are treated
  % as exposure:
  %
  %   normal   = values above threshold mean exposure
  %   opposite = values below threshold mean exposure
  %
  % For ice-volume or d18O-style drivers, opposite is often appropriate
  if isfield(model_inputs,'data_use') && ~isempty(model_inputs.data_use)
      driver.data_use = model_inputs.data_use;
  elseif ~isfield(driver,'data_use') || isempty(driver.data_use)
      if isfield(driver.time_series,'data_use') && ~isempty(driver.time_series.data_use)
          driver.data_use = driver.time_series.data_use;
      else
          driver.data_use = 'normal';
      end
  end

  driver.model_interval = model_interval;


  % -----------------------------------------------------------------------
  % Check and standardise model inputs
  % -----------------------------------------------------------------------

  if ~isfield(model_inputs,'nuclides') || isempty(model_inputs.nuclides)
      model_inputs.nuclides = ["10Be","14C","26Al"];
  end

  if ~isfield(model_inputs,'snow_depth_bnds')
      model_inputs.snow_depth_bnds = [];
  end
  if ~isfield(model_inputs,'subaerial_erosion_bnds')
      model_inputs.subaerial_erosion_bnds = [];
  end
  if ~isfield(model_inputs,'subglacial_erosion_bnds')
      model_inputs.subglacial_erosion_bnds = [];
  end
  if ~isfield(model_inputs,'frac_buried_bnds')
      model_inputs.frac_buried_bnds = [];
  end
  if ~isfield(model_inputs,'burial_frac_bnds')
      model_inputs.burial_frac_bnds = [];
  end

  check_bounds(model_inputs.threshold_frac_bnds,'threshold_frac_bnds');
  if any(model_inputs.threshold_frac_bnds < 0) || any(model_inputs.threshold_frac_bnds > 1)
      error('threshold_frac_bnds must lie between 0 and 1.');
  end

  check_bounds(model_inputs.start_time_bnds,'start_time_bnds');

  % User-facing start-time bounds are in ka BP. time_series_logical.m uses
  % years BP internally, so check against the driver length in years.
  max_driver_time_yr = max(driver.time_series.data(:,1));
  if model_inputs.start_time_bnds(2) .* 1000 > max_driver_time_yr
      error('start_time_bnds exceed the maximum age of the time-series driver.');
  end


  % -----------------------------------------------------------------------
  % Check requested nuclides
  % -----------------------------------------------------------------------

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
  % Re-organise sample data into model-data cell arrays
  % -----------------------------------------------------------------------

  out = struct();

  if do_core
      core_data = prepare_model_data(sample_data_core,model10,model14,model26);
      out.core_data = core_data;
  end

  if do_transect
      transect_data = prepare_model_data(sample_data_transect,model10,model14,model26);
      out.transect_data = transect_data;
  end


  % -----------------------------------------------------------------------
  % Generate one shared set of random model inputs
  % -----------------------------------------------------------------------

  out.model_type = 'timeseries';

  % Preserve production-rate provenance from get_pars.m, including any user
  % overrides. Compact save mode may strip heavy pp structures, so keep this
  % lightweight metadata at top level.
  out.production_rates_applied = collect_production_rates(sample_data_core,sample_data_transect);
  out.data_type = data_type_label;
  out.driver = driver;
  out.model_interval = model_interval;
  out.n_iterations = n_iterations;
  out.MC_iterations = n_iterations;
  out.nuclides_modelled = requested_nuclides;
  out.threshold_frac_bnds = model_inputs.threshold_frac_bnds;
  out.start_time_bnds = model_inputs.start_time_bnds;
  out.data_use = driver.data_use;

  out.density_snow = 0.27; % g cm^-3
  out.density_ice = 0.917; % g cm^-3
  out.rock_density = infer_rock_density(model_inputs,sample_data_core,sample_data_transect,do_core,do_transect);
  out.core_density = out.rock_density;
  out.transect_density = out.rock_density;

  % Random threshold and start-time arrays
  out.rand_threshold_frac = param_rand_gen( ...
      model_inputs.threshold_frac_bnds(1),model_inputs.threshold_frac_bnds(2),n_iterations);

  out.rand_start_t = param_rand_gen( ...
      model_inputs.start_time_bnds(1),model_inputs.start_time_bnds(2),n_iterations);

  if is_valid_bounds_field(model_inputs,'snow_depth_bnds')
      out.rand_snow_depth = param_rand_gen(model_inputs.snow_depth_bnds(1),model_inputs.snow_depth_bnds(2),n_iterations);
      out.snow_depth_bnds = model_inputs.snow_depth_bnds;
  end

  if is_valid_bounds_field(model_inputs,'subaerial_erosion_bnds')
      out.rand_subaerial_ero = param_rand_gen(model_inputs.subaerial_erosion_bnds(1),model_inputs.subaerial_erosion_bnds(2),n_iterations);
      out.subaerial_erosion_bnds = model_inputs.subaerial_erosion_bnds;
  end

  if is_valid_bounds_field(model_inputs,'subglacial_erosion_bnds')
      out.rand_subglacial_ero = param_rand_gen(model_inputs.subglacial_erosion_bnds(1),model_inputs.subglacial_erosion_bnds(2),n_iterations);
      out.subglacial_erosion_bnds = model_inputs.subglacial_erosion_bnds;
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

  if is_valid_bounds_field(model_inputs,'frac_buried_bnds')
      out.rand_frac_buried = param_rand_gen(model_inputs.frac_buried_bnds(1),model_inputs.frac_buried_bnds(2),n_iterations);
      out.frac_buried_bnds = model_inputs.frac_buried_bnds;
  elseif is_valid_bounds_field(model_inputs,'burial_frac_bnds')
      out.rand_frac_buried = param_rand_gen(model_inputs.burial_frac_bnds(1),model_inputs.burial_frac_bnds(2),n_iterations);
      out.frac_buried_bnds = model_inputs.burial_frac_bnds;
  end

  % Forward-model options
  if isfield(model_inputs,'time_dependent_scaling')
      out.time_dependent_scaling = model_inputs.time_dependent_scaling;
  else
      out.time_dependent_scaling = false;
  end

  if exist('infer_fm_options','file')
      out.fm_options = infer_fm_options(out);
  else
      out.fm_options = infer_fm_options_local(out);
  end


  % Copy constant model settings into the structure passed to engines
  optional_fields_to_copy = {'ice_cover_depth_m','sample_height_m','erratic_height_m', ...
      'sample_positions_m','sample_elevations_m','transect_type','consistency_rule', ...
      'time_dependent_scaling','time_dependent_cover','time_dependent_erosion', ...
      'acceptance_mode','sigma_level','combine_mode','chi2_threshold','reduced_chi2_threshold', ...
      'logL_threshold','n_effective_params','initial_inventory_mode','fit_options'};

  for f = 1:numel(optional_fields_to_copy)
      field_name = optional_fields_to_copy{f};
      if isfield(model_inputs,field_name)
          out.(field_name) = model_inputs.(field_name);
      end
  end


  % Optional burial fractions for transect samples, where burial fraction 
  % may vary with sample position, specific to the transect engine where 
  % sample-specific histories are evaluated.
  if do_transect && isfield(out,'rand_frac_buried')
      sample_positions = get_sample_positions_from_data(transect_data);
      pos_scaled = rescale_positions(sample_positions);
      out.sample_frac_buried = NaN(n_iterations,numel(sample_positions));
      for i = 1:n_iterations
          out.sample_frac_buried(i,:) = out.rand_frac_buried(i) .* pos_scaled;
      end
  end


  % -----------------------------------------------------------------------
  % Run model for core samples
  % -----------------------------------------------------------------------

  if do_core
      disp(' '); disp('Time-series history for bedrock core');

      core_fig = [];
      if plotfig
          core_fig = plot_core_concs(sample_data_core,1);
          drawnow
      end

      core_inputs = out;
      out.bestfits_core = timeseries_core(core_data,driver,core_inputs,model_interval,n_iterations,core_fig);

      out.bestfits_core.consistent_1014 = out.bestfits_core.consistent_N10 & out.bestfits_core.consistent_N14;
      out.bestfits_core.consistent_1026 = out.bestfits_core.consistent_N10 & out.bestfits_core.consistent_N26;
      out.bestfits_core.model_type = 'timeseries';
      out.bestfits_core.data_type = 'core';
  end


  % -----------------------------------------------------------------------
  % Run model for transect samples
  % -----------------------------------------------------------------------

  if do_transect
      disp(' '); disp('Time-series history for transect samples');

      transect_inputs = out;
      % The transect engine creates the live figure when requested
      transect_fig = [];
      if plotfig
          transect_fig = true;
      end
      out.bestfits_transect = timeseries_transect(transect_data,driver,transect_inputs,model_interval,n_iterations,transect_fig);

      out.bestfits_transect.consistent_1014 = out.bestfits_transect.consistent_N10 & out.bestfits_transect.consistent_N14;
      out.bestfits_transect.consistent_1026 = out.bestfits_transect.consistent_N10 & out.bestfits_transect.consistent_N26;
      out.bestfits_transect.model_type = 'timeseries';
      out.bestfits_transect.data_type = 'transect';
  end


  % -----------------------------------------------------------------------
  % Evaluate combined consistency between core and transect results
  % -----------------------------------------------------------------------

  if do_core && do_transect
      out.bestfits_combined = combine_core_transect(out.bestfits_core,out.bestfits_transect,n_iterations);
      out.bestfits_combined = recompute_combined_mc_formal_fit( ...
          out.bestfits_combined,out.bestfits_core,out.bestfits_transect, ...
          core_data,transect_data,model_inputs);
      disp('Combined core + transect consistency fields calculated.');
  end

  out.model_inputs = model_inputs;

  % MC result summaries
  out = summarise_mc_results(out);

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%% Local functions %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [do_core,do_transect,data_type_label] = parse_data_type(data_type)

    data_strings = lower(string(data_type));

    do_core = any(ismember(data_strings,["core","cores","depth","depth_profile","core_transect","both"]));
    do_transect = any(ismember(data_strings,["transect","surface","surfaces","erratic","erratics","core_transect","both"]));

    if ~do_core && ~do_transect
        error('data_type must include "core", "transect", "core_transect" or "both".');
    end

    if do_core && do_transect
        data_type_label = 'core_transect';
    elseif do_core
        data_type_label = 'core';
    else
        data_type_label = 'transect';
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

        optional_metadata = {'lat','latitude','lon','longitude','elevation','elev', ...
            'site_elevation','site_elevation_m','position','rel_position','pressure','shielding'};

        for mf = 1:numel(optional_metadata)
            this_field = optional_metadata{mf};

            if isfield(sample_data.s{a},this_field)
                data_out{a}.(this_field) = sample_data.s{a}.(this_field);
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


function recent_exp = get_recent_exposure(model_inputs,sample_data_core,sample_data_transect,do_core,do_transect,model10,model14,model26)

    recent_exp = [];

    if ~isfield(model_inputs,'recent_expo_sample') || isempty(model_inputs.recent_expo_sample)
        return
    end

    target = string(model_inputs.recent_expo_sample);

    candidate_data = {};
    if do_core
        candidate_data{end+1} = sample_data_core;
    end
    if do_transect
        candidate_data{end+1} = sample_data_transect;
    end

    for d = 1:numel(candidate_data)
        sample_data = candidate_data{d};

        if ~isfield(sample_data,'ages')
            continue
        end

        for s = 1:numel(sample_data.s)
            this_name = string(sample_data.s{s}.name);
            if any(this_name == target)

                if model14 && isfield(sample_data.ages,'C14') && size(sample_data.ages.C14,1) >= s
                    recent_exp = sample_data.ages.C14(s,1) ./ 1000;
                    return
                elseif model10 && isfield(sample_data.ages,'Be10') && size(sample_data.ages.Be10,1) >= s
                    recent_exp = sample_data.ages.Be10(s,1) ./ 1000;
                    return
                elseif model26 && isfield(sample_data.ages,'Al26') && size(sample_data.ages.Al26,1) >= s
                    recent_exp = sample_data.ages.Al26(s,1) ./ 1000;
                    return
                end

            end
        end
    end

    error('recent_expo_sample was specified, but a usable exposure age was not found.');

end


function sample_positions = get_sample_positions_from_data(data)

    sample_positions = NaN(1,numel(data));

    for i = 1:numel(data)
        if isfield(data{i},'position') && ~isempty(data{i}.position)
            sample_positions(i) = data{i}.position;
        elseif isfield(data{i},'rel_position') && ~isempty(data{i}.rel_position)
            sample_positions(i) = data{i}.rel_position;
        elseif isfield(data{i},'elevation') && ~isempty(data{i}.elevation)
            sample_positions(i) = data{i}.elevation;
        elseif isfield(data{i},'elev') && ~isempty(data{i}.elev)
            sample_positions(i) = data{i}.elev;
        end
    end

    if any(isnan(sample_positions))
        sample_positions = 1:numel(data);
    end

end


function pos_scaled = rescale_positions(sample_positions)

    sample_positions = sample_positions(:)';

    if numel(unique(sample_positions)) <= 1
        pos_scaled = zeros(size(sample_positions));
    else
        pos_scaled = (sample_positions - min(sample_positions)) ./ ...
            (max(sample_positions) - min(sample_positions));
    end

end


function value = get_indexed_top_level_value(values,index)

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

    combined = struct();

    combined.model_type = 'timeseries';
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


function fm_options = infer_fm_options_local(model_inputs)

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
