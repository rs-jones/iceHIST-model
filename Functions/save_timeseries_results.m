%
% save_info = save_timeseries_results(MC_results,input_name,driver_name)
% save_info = save_timeseries_results(MC_results,input_name,driver_name,out_dir)
% save_info = save_timeseries_results(MC_results,input_name,driver_name,out_dir,save_mode)
%
% Saves the output from the time-series model to a descriptive .mat file.
%
% The default save mode is 'compact', which removes large CRONUScalc
% production/scaling structures from saved sample data while retaining the
% measured data, predictions, misfits and random scenario arrays needed for
% post-processing. Use save_mode = 'full' to save the complete MC_results
% structure for debugging.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function save_info = save_timeseries_results(MC_results,input_name,driver_name,out_dir,save_mode)

  % -----------------------------------------------------------------------
  % Parse inputs
  % -----------------------------------------------------------------------

  if nargin < 1 || nargin > 5
      error('save_timeseries_results has wrong number of inputs!');
  end

  if ~isstruct(MC_results)
      error('MC_results must be a structure returned by run_timeseries.m.');
  end

  if nargin < 2 || isempty(input_name)
      input_name = 'inputData';
  end

  if nargin < 3 || isempty(driver_name)
      driver_name = infer_driver_name(MC_results);
  end

  if nargin < 4 || isempty(out_dir)
      out_dir = 'Results';
  end

  if nargin < 5 || isempty(save_mode)
      save_mode = 'compact';
  end

  % Allow save_timeseries_results(MC_results,input_name,driver_name,'full')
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
  % Build save metadata and descriptive output filename
  % -----------------------------------------------------------------------

  save_info = struct();

  save_info.created = datestr(now);
  save_info.model_type = get_field_default(MC_results,'model_type','timeseries');
  save_info.data_type = get_field_default(MC_results,'data_type','core');
  save_info.input_name = input_name;
  save_info.driver_name = char(string(driver_name));
  save_info.driver_short_name = infer_driver_short_name(MC_results,driver_name);
  save_info.save_mode = save_mode;
  save_info.model_interval = get_field_default(MC_results,'model_interval',[]);
  save_info.n_iterations = get_field_default(MC_results,'n_iterations',[]);
  save_info.nuclides_modelled = get_field_default(MC_results,'nuclides_modelled',[]);
  save_info.threshold_frac_bnds = get_field_default(MC_results,'threshold_frac_bnds',[]);
  save_info.start_time_bnds_ka = get_field_default(MC_results,'start_time_bnds',[]);
  save_info.data_use = get_field_default(MC_results,'data_use','normal');

  if isfield(MC_results,'model_inputs')
      save_info.model_inputs = MC_results.model_inputs;
  end

  save_label = make_compact_label(MC_results,input_name,driver_name);

  out_file = [save_label '_' datestr(now,'yyyymmdd_HHMMSS') '.mat'];
  out_path = fullfile(out_dir,out_file);

  save_info.filename = out_file;
  save_info.filepath = out_path;
  save_info.out_dir = out_dir;
  save_info.compact_save = strcmp(save_mode,'compact');
  save_info.full_sample_structures_saved = strcmp(save_mode,'full');


  % -----------------------------------------------------------------------
  % Save compact or full results
  % -----------------------------------------------------------------------

  if strcmp(save_mode,'compact')
      MC_results_to_save = compact_results(MC_results);
  else
      MC_results_to_save = MC_results;
  end

  MC_results_to_save.save_info = save_info;
  MC_results = MC_results_to_save;

  save(out_path,'MC_results','save_info','-v7.3');

  disp(['Saved time-series model results to ' out_path ' (' save_mode ' save)'])

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%% Local functions %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function save_label = make_compact_label(MC_results,input_name,driver_name)

    model_type = get_field_default(MC_results,'model_type','timeseries');
    data_type = get_field_default(MC_results,'data_type','core');
    data_type = normalise_data_type_label(data_type);

    input_label = input_name_to_label(input_name);
    driver_label = sanitise_label(infer_driver_short_name(MC_results,driver_name));

    data_use = char(string(get_field_default(MC_results,'data_use','normal')));
    data_use = sanitise_label(data_use);

    nuclides = get_field_default(MC_results,'nuclides_modelled',[]);
    nuclide_label = nuclides_to_label(nuclides);

    interval = get_field_default(MC_results,'model_interval',[]);
    n_iterations = get_field_default(MC_results,'n_iterations',[]);

    threshold_part = '';
    start_part = '';

    if isfield(MC_results,'model_inputs')
        mi = MC_results.model_inputs;
        if isfield(mi,'threshold_frac_bnds')
            threshold_part = ['_thr' bounds_string(mi,'threshold_frac_bnds')];
        end
        if isfield(mi,'start_time_bnds')
            start_part = ['_start' bounds_string(mi,'start_time_bnds') 'ka'];
        end
    elseif isfield(MC_results,'threshold_frac_bnds') || isfield(MC_results,'start_time_bnds')
        if isfield(MC_results,'threshold_frac_bnds')
            threshold_part = ['_thr' bounds_string(MC_results,'threshold_frac_bnds')];
        end
        if isfield(MC_results,'start_time_bnds')
            start_part = ['_start' bounds_string(MC_results,'start_time_bnds') 'ka'];
        end
    end

    if isempty(interval)
        interval_part = '';
    else
        interval_part = ['_int' num2str(interval) 'yr'];
    end

    if isempty(n_iterations)
        iter_part = '';
    else
        iter_part = ['_n' num2str(n_iterations)];
    end

    tdsf = '';
    if isfield(MC_results,'fm_options') && isfield(MC_results.fm_options,'time_dependent_scaling') && ...
            MC_results.fm_options.time_dependent_scaling
        tdsf = '_TDSF';
    end

    save_label = [char(string(model_type)) '_' data_type '_' input_label '_' driver_label '_' ...
        data_use '_' nuclide_label threshold_part start_part interval_part iter_part tdsf];

    save_label = sanitise_label(save_label);

end


function out = compact_results(in)

    out = in;

    sample_fields = {'core_data','transect_data'};

    for f = 1:numel(sample_fields)
        field_name = sample_fields{f};
        if isfield(out,field_name)
            out.(field_name) = compact_sample_cell(out.(field_name));
        end
    end

    bestfit_fields = {'bestfits_core','bestfits_transect'};
    for f = 1:numel(bestfit_fields)
        field_name = bestfit_fields{f};
        if isfield(out,field_name) && isfield(out.(field_name),'data')
            out.(field_name).data = compact_sample_cell(out.(field_name).data);
        end
    end

end


function data_out = compact_sample_cell(data_in)

    data_out = data_in;

    if ~iscell(data_out)
        return
    end

    heavy_fields = {'pp','sp','sp10','sp14','sp26','sp1026', ...
        'sf','sf10','sf14','sf26','sf1026', ...
        'cp','cp10','cp14','cp26','cp1026'};

    for i = 1:numel(data_out)
        for h = 1:numel(heavy_fields)
            if isfield(data_out{i},heavy_fields{h})
                data_out{i} = rmfield(data_out{i},heavy_fields{h});
            end
        end
    end

end


function label = input_name_to_label(input_name)

    if isstruct(input_name)
        parts = {};
        if isfield(input_name,'core')
            parts{end+1} = ['core' char(string(input_name.core))];
        end
        if isfield(input_name,'transect')
            parts{end+1} = ['transect' char(string(input_name.transect))];
        end
        label = strjoin(parts,'_');
    elseif iscell(input_name)
        label = strjoin(cellfun(@char,input_name,'UniformOutput',false),'_');
    else
        label = char(string(input_name));
    end

    label = sanitise_label(label);

end


function out = bounds_string(s,field_name)

    vals = s.(field_name);
    out = sprintf('%gto%g',vals(1),vals(2));

end


function label = nuclides_to_label(nuclides)

    if isempty(nuclides)
        label = 'nuclides';
        return
    end

    nuclides = string(nuclides);
    label = strjoin(cellstr(nuclides),'_');
    label = sanitise_label(label);

end


function label = normalise_data_type_label(data_type)

    if iscell(data_type)
        data_type = strjoin(data_type,'_');
    elseif isstring(data_type)
        data_type = char(strjoin(data_type,'_'));
    end

    data_type = lower(char(string(data_type)));

    if contains(data_type,'core') && contains(data_type,'transect')
        label = 'core_transect';
    elseif contains(data_type,'transect') || contains(data_type,'surface')
        label = 'transect';
    else
        label = 'core';
    end

end


function driver_name = infer_driver_name(MC_results)

    driver_name = 'timeSeriesDriver';

    if isfield(MC_results,'driver')
        d = MC_results.driver;
        if isfield(d,'source_file')
            driver_name = d.source_file;
        elseif isfield(d,'file')
            driver_name = d.file;
        elseif isfield(d,'name')
            driver_name = d.name;
        elseif isfield(d,'time_series') && isfield(d.time_series,'short_name')
            driver_name = d.time_series.short_name;
        elseif isfield(d,'time_series') && isfield(d.time_series,'name')
            driver_name = d.time_series.name;
        end
    end

end


function driver_short = infer_driver_short_name(MC_results,driver_name)

    driver_short = char(string(driver_name));

    if isfield(MC_results,'driver') && isfield(MC_results.driver,'time_series')
        ts = MC_results.driver.time_series;
        if isfield(ts,'short_name') && ~isempty(ts.short_name)
            driver_short = char(string(ts.short_name));
        elseif isfield(ts,'name') && ~isempty(ts.name)
            driver_short = char(string(ts.name));
        end
    end

end


function label = sanitise_label(label)

    label = char(string(label));
    label = regexprep(label,'[^A-Za-z0-9_\-]','');
    label = regexprep(label,'_+','_');

end


function value = get_field_default(s,field_name,default_value)

    value = default_value;

    if isstruct(s) && isfield(s,field_name) && ~isempty(s.(field_name))
        value = s.(field_name);
    end

end
