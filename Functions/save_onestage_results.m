%
% save_info = save_onestage_results(MC_results)
% save_info = save_onestage_results(MC_results,input_name)
% save_info = save_onestage_results(MC_results,input_name,out_dir)
% save_info = save_onestage_results(MC_results,input_name,out_dir,save_mode)
%
% Saves the output from the one-stage model to a descriptive .mat file.
%
% This helper is used by the core-only, transect-only and combined
% core+transect front-end scripts.
%
% The main output variable saved to disk is MC_results. A small save_info
% structure is also added to MC_results before saving, recording the output
% file, creation time, data type, cover mode, nuclides and key model
% settings.
%
% INPUTS
%
% MC_results    output structure from run_onestage.m
%
% input_name    optional input-data name. This may be:
%                 - a char/string for core-only or transect-only runs
%                 - a struct with fields .core and .transect for combined
%                   runs
%                 - a 1x2 cell array, {core_input_name,transect_input_name}
%
% out_dir       optional output folder; default is 'Results'
%
% save_mode     optional: 'compact' or 'full'. Default is 'compact'.
%               'compact' removes large CRONUScalc production/scaling
%               structures from saved sample data while retaining the
%               measured data and model outputs needed for post-processing.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function save_info = save_onestage_results(MC_results,input_name,out_dir,save_mode)

  % Check inputs
  if (nargin < 1 || nargin > 4)
      error('save_onestage_results has wrong number of inputs!');
  end

  if nargin < 2 || isempty(input_name)
      input_name = 'unknownInput';
  end

  if nargin < 3 || isempty(out_dir)
      out_dir = 'Results';
  end

  if nargin < 4 || isempty(save_mode)
      save_mode = 'compact';
  end

  % Allow the third input to be used as save_mode for convenience, e.g.
  % save_onestage_results(MC_results,input_name,'full').
  if ischar(out_dir) || isstring(out_dir)
      if any(strcmpi(char(string(out_dir)),{'compact','full'}))
          save_mode = char(string(out_dir));
          out_dir = 'Results';
      end
  end

  save_mode = lower(char(string(save_mode)));

  if ~any(strcmp(save_mode,{'compact','full'}))
      error('save_mode must be ''compact'' or ''full''.');
  end

  if ~exist(out_dir,'dir')
      mkdir(out_dir);
  end


  % -----------------------------------------------------------------------
  % Extract key labels
  % -----------------------------------------------------------------------

  model_type = get_field_default(MC_results,'model_type','onestage');
  data_type = get_field_default(MC_results,'data_type','core');
  data_type = normalise_data_type_label(data_type);

  cover_mode = get_field_default(MC_results,'cover_mode','onestage');
  final_state = get_field_default(MC_results,'final_state','state');
  transect_type = get_field_default(MC_results,'transect_type',[]);

  if isfield(MC_results,'nuclides_modelled') && ~isempty(MC_results.nuclides_modelled)
      nuclides = string(MC_results.nuclides_modelled);
  else
      nuclides = "unknownNuclides";
  end

  nuclide_label = strjoin(cellstr(nuclides),'_');

  input_info = normalise_input_names(input_name,data_type);
  input_label = safe_label(input_info.label);

  if isfield(MC_results,'start_time_bnds')
      start_label = bounds_label('start',MC_results.start_time_bnds,'ka');
  elseif isfield(MC_results,'rand_start_t')
      start_label = 'startSampled';
  else
      start_label = 'startUnknown';
  end

  if isfield(MC_results,'model_interval')
      interval_label = ['int' num2str(MC_results.model_interval) 'yr'];
  else
      interval_label = 'intUnknown';
  end

  if isfield(MC_results,'MC_iterations')
      n_label = ['n' num2str(MC_results.MC_iterations)];
  else
      n_label = 'nUnknown';
  end

  if isfield(MC_results,'time_dependent_scaling') && MC_results.time_dependent_scaling
      scaling_label = 'TDSF';
  elseif isfield(MC_results,'fm_options') && isfield(MC_results.fm_options,'time_dependent_scaling') && MC_results.fm_options.time_dependent_scaling
      scaling_label = 'TDSF';
  else
      scaling_label = 'currentSF';
  end

  % Add a compact mode-specific label. Keep filenames descriptive but not too
  % long; detailed settings are stored in save_info and MC_results.
  if strcmpi(char(cover_mode),'constant')

      if isfield(MC_results,'final_duration_bnds')
          mode_extra = bounds_label('finalDur',MC_results.final_duration_bnds,'ka');
      elseif isfield(MC_results,'exposure_duration_bnds') && isfield(MC_results,'burial_duration_bnds')
          mode_extra = [bounds_label('expo',MC_results.exposure_duration_bnds,'ka') '_' ...
                        bounds_label('bur',MC_results.burial_duration_bnds,'ka')];
      else
          mode_extra = 'constant';
      end

      if isfield(MC_results,'cover_depth_bnds') && ~isempty(MC_results.cover_depth_bnds)
          cover_label = bounds_label('cover',MC_results.cover_depth_bnds,'m');
          mode_extra = [mode_extra '_' cover_label];
      end

  elseif strcmpi(char(cover_mode),'linear_thinning')

      if isfield(MC_results,'thinning_rate_bnds')
          rate_label = bounds_label('thin',MC_results.thinning_rate_bnds,'mka');
      else
          rate_label = 'thinSampled';
      end

      if isfield(MC_results,'thinning_end_bnds')
          end_label = bounds_label('end',MC_results.thinning_end_bnds,'ka');
      else
          end_label = 'endUnknown';
      end

      mode_extra = [rate_label '_' end_label];

      if ~isempty(transect_type) && any(strcmpi(char(data_type),{'transect','core_transect'}))
          mode_extra = [mode_extra '_' safe_label(char(transect_type))];
      end

  else

      mode_extra = safe_label(char(cover_mode));

  end


  % -----------------------------------------------------------------------
  % Build filename and metadata
  % -----------------------------------------------------------------------

  timestamp = datestr(now,'yyyymmdd_HHMMSS');

  out_name = ['Onestage_' ...
              safe_label(char(data_type)) '_' ...
              safe_label(char(cover_mode)) '_' ...
              safe_label(char(final_state)) '_' ...
              safe_label(nuclide_label) '_' ...
              safe_label(start_label) '_' ...
              safe_label(mode_extra) '_' ...
              safe_label(interval_label) '_' ...
              safe_label(n_label) '_' ...
              scaling_label '_' ...
              timestamp '.mat'];

  out_path = fullfile(out_dir,out_name);

  save_info = struct();

  save_info.filepath = out_path;
  save_info.filename = out_name;
  save_info.out_dir = out_dir;
  save_info.created = datestr(now);

  save_info.input_name = input_name;
  save_info.input_label = input_label;
  save_info.core_input_name = input_info.core;
  save_info.transect_input_name = input_info.transect;

  save_info.model_type = model_type;
  save_info.data_type = data_type;
  save_info.cover_mode = cover_mode;
  save_info.final_state = final_state;
  save_info.transect_type = transect_type;
  save_info.consistency_rule = get_field_default(MC_results,'consistency_rule',[]);

  save_info.nuclides = nuclides;

  save_info.model_interval = get_field_default(MC_results,'model_interval',[]);
  save_info.MC_iterations = get_field_default(MC_results,'MC_iterations',[]);

  save_info.start_time_bnds = get_field_default(MC_results,'start_time_bnds',[]);
  save_info.final_duration_bnds = get_field_default(MC_results,'final_duration_bnds',[]);
  save_info.exposure_duration_bnds = get_field_default(MC_results,'exposure_duration_bnds',[]);
  save_info.burial_duration_bnds = get_field_default(MC_results,'burial_duration_bnds',[]);

  save_info.cover_type = get_field_default(MC_results,'cover_type',[]);
  save_info.cover_depth_bnds = get_field_default(MC_results,'cover_depth_bnds',[]);
  save_info.cover_depth_m = get_field_default(MC_results,'cover_depth_m',[]);

  save_info.snow_depth_bnds = get_field_default(MC_results,'snow_depth_bnds',[]);
  save_info.subaerial_erosion_bnds = get_field_default(MC_results,'subaerial_erosion_bnds',[]);
  save_info.subglacial_erosion_bnds = get_field_default(MC_results,'subglacial_erosion_bnds',[]);

  save_info.thinning_rate_bnds = get_field_default(MC_results,'thinning_rate_bnds',[]);
  save_info.thinning_end_bnds = get_field_default(MC_results,'thinning_end_bnds',[]);
  save_info.initial_ice_surface_m = get_field_default(MC_results,'initial_ice_surface_m',[]);
  save_info.initial_ice_surface_bnds = get_field_default(MC_results,'initial_ice_surface_bnds',[]);
  save_info.final_ice_surface_m = get_field_default(MC_results,'final_ice_surface_m',[]);
  save_info.site_elevation_m = get_field_default(MC_results,'site_elevation_m',[]);
  save_info.sample_positions_m = get_field_default(MC_results,'sample_positions_m',[]);
  save_info.sample_elevations_m = get_field_default(MC_results,'sample_elevations_m',[]);
  save_info.sample_height_m = get_field_default(MC_results,'sample_height_m',[]);
  save_info.erratic_height_m = get_field_default(MC_results,'erratic_height_m',[]);

  save_info.time_dependent_scaling = strcmp(scaling_label,'TDSF');

  if isfield(MC_results,'fm_options')
      save_info.fm_options = MC_results.fm_options;
  end

  if isfield(MC_results,'bestfits_combined')
      save_info.has_combined_results = true;
  else
      save_info.has_combined_results = false;
  end

  save_info.save_mode = save_mode;
  save_info.compact_save = strcmp(save_mode,'compact');
  save_info.full_sample_structures_saved = strcmp(save_mode,'full');


  % -----------------------------------------------------------------------
  % Save
  % -----------------------------------------------------------------------

  % Compact saving removes large CRONUScalc production/scaling structures
  % from the stored sample data. These structures are needed for model
  % calculation, but not for the standard post-processing plots. This keeps
  % result files usable for large Monte Carlo runs.
  if strcmp(save_mode,'compact')
      MC_results_to_save = make_compact_MC_results(MC_results);
  else
      MC_results_to_save = MC_results;
  end

  MC_results_to_save.save_info = save_info;
  MC_results = MC_results_to_save;

  save(out_path,'MC_results','save_info','-v7.3');

  disp(['Saved one-stage model results to ' out_path ' (' save_mode ' save)'])

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%% Local functions %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function value = get_field_default(s,field_name,default_value)

    value = default_value;

    if isfield(s,field_name) && ~isempty(s.(field_name))
        value = s.(field_name);
    end

end


function label = bounds_label(prefix,bounds,unit_label)

    if isempty(bounds) || numel(bounds) ~= 2
        label = [prefix 'Unknown'];
        return
    end

    label = sprintf('%s%gto%g%s',prefix,bounds(1),bounds(2),unit_label);
    label = strrep(label,'.','p');

end


function label = safe_label(label)

    if isstring(label)
        label = char(label);
    elseif iscell(label)
        label = strjoin(label,'_');
    elseif isnumeric(label)
        label = num2str(label);
    end

    label = regexprep(label,'[^A-Za-z0-9_]','');
    label = strrep(label,'__','_');

    if isempty(label)
        label = 'unknown';
    end

end


function label = normalise_data_type_label(data_type)

    if isstring(data_type)
        data_type = char(data_type);
    elseif iscell(data_type)
        data_type = strjoin(data_type,'_');
    end

    label = lower(strtrim(data_type));
    label = strrep(label,'+','_');
    label = strrep(label,' ','_');
    label = strrep(label,'-','_');

    if any(strcmp(label,{'both','all','core_surface','core_and_transect','coretransect'}))
        label = 'core_transect';
    elseif strcmp(label,'surface')
        label = 'transect';
    end

end


function input_info = normalise_input_names(input_name,data_type)

    input_info = struct();
    input_info.core = [];
    input_info.transect = [];

    if isstruct(input_name)

        if isfield(input_name,'core')
            input_info.core = input_name.core;
        end
        if isfield(input_name,'transect')
            input_info.transect = input_name.transect;
        elseif isfield(input_name,'surface')
            input_info.transect = input_name.surface;
        end

    elseif iscell(input_name)

        if numel(input_name) >= 1
            input_info.core = input_name{1};
        end
        if numel(input_name) >= 2
            input_info.transect = input_name{2};
        end

    else

        % For scalar input names, assign to core or transect according to the
        % actual run type. Combined runs should normally pass a struct or
        % cell array so both input names are preserved.
        if strcmpi(char(data_type),'transect')
            input_info.transect = input_name;
        else
            input_info.core = input_name;
        end

    end

    labels = {};

    if ~isempty(input_info.core)
        labels{end+1} = ['core_' char(string(input_info.core))];
    end
    if ~isempty(input_info.transect)
        labels{end+1} = ['transect_' char(string(input_info.transect))];
    end

    if isempty(labels)
        input_info.label = 'unknownInput';
    else
        input_info.label = strjoin(labels,'_');
    end

end



function MC_out = make_compact_MC_results(MC_in)

    % Keep all scenario-level outputs, random arrays, misfits and consistency
    % fields, but strip large CRONUScalc production/scaling structures from
    % saved sample data. This is intended for results archiving and plotting,
    % not for resuming a forward-model calculation from the saved file.

    MC_out = MC_in;

    if isfield(MC_out,'core_data')
        MC_out.core_data = strip_data_array(MC_out.core_data);
    end

    if isfield(MC_out,'transect_data')
        MC_out.transect_data = strip_data_array(MC_out.transect_data);
    end

    if isfield(MC_out,'bestfits_core') && isfield(MC_out.bestfits_core,'data')
        MC_out.bestfits_core.data = strip_data_array(MC_out.bestfits_core.data);
    end

    if isfield(MC_out,'bestfits_transect') && isfield(MC_out.bestfits_transect,'data')
        MC_out.bestfits_transect.data = strip_data_array(MC_out.bestfits_transect.data);
    end

end


function data_out = strip_data_array(data_in)

    if isempty(data_in)
        data_out = data_in;
        return
    end

    if iscell(data_in)

        data_out = cell(size(data_in));

        for ii = 1:numel(data_in)
            data_out{ii} = strip_sample_struct(data_in{ii});
        end

    elseif isstruct(data_in)

        data_out = data_in;

        for ii = 1:numel(data_in)
            data_out(ii) = strip_sample_struct(data_in(ii));
        end

    else

        data_out = data_in;

    end

end


function sample_out = strip_sample_struct(sample_in)

    if ~isstruct(sample_in)
        sample_out = sample_in;
        return
    end

    % Whitelist fields needed by the standard plotting and interpretation
    % routines. CRONUScalc fields such as pp, sp*, sf* and cp* are deliberately
    % omitted because they dominate saved file size and are not needed for
    % post-processing predicted/measured concentrations.
    keep_fields = { ...
        'name','sample_name','long_name', ...
        'N10','dN10','weight10','nuclide10', ...
        'N14','dN14','weight14','nuclide14', ...
        'N26','dN26','weight26','nuclide26', ...
        'top_z','bottom_z','top_z_cm','bottom_z_cm', ...
        'top_z_10','bottom_z_10','top_z_14','bottom_z_14','top_z_26','bottom_z_26', ...
        'top_z_gcm2','bottom_z_gcm2', ...
        'top_z_gcm2_10','bottom_z_gcm2_10', ...
        'top_z_gcm2_14','bottom_z_gcm2_14', ...
        'top_z_gcm2_26','bottom_z_gcm2_26', ...
        'density','density_10','density_14','density_26', ...
        'piece_names_10','piece_names_14','piece_names_26', ...
        'position','rel_position','elevation','elev','site_elevation_m', ...
        'erratic_height_m','sample_height_m', ...
        'lat','lon','latitude','longitude','pressure','shielding', ...
        'thickness','sample_thickness','collection_year','year'};

    sample_out = struct();

    for kk = 1:numel(keep_fields)
        this_field = keep_fields{kk};
        if isfield(sample_in,this_field)
            sample_out.(this_field) = sample_in.(this_field);
        end
    end

end

