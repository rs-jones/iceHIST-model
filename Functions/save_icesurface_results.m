%
% save_info = save_icesurface_results(MC_results,input_name)
% save_info = save_icesurface_results(MC_results,input_name,out_dir)
% save_info = save_icesurface_results(MC_results,input_name,out_dir,save_mode)
%
% Saves the output from the IceSurface model to a descriptive .mat file.
%
% This helper is used by the core-only, transect-only and combined
% core+transect IceSurface front-end scripts.
%
% The default save mode is 'compact', which removes large CRONUScalc
% production/scaling structures from saved sample data while retaining the
% measured data, predictions, misfits, scenario parameters and plotting
% metadata needed for post-processing. Use save_mode = 'full' to save the
% complete MC_results structure for debugging.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function save_info = save_icesurface_results(MC_results,input_name,out_dir,save_mode)

  % -----------------------------------------------------------------------
  % Parse inputs
  % -----------------------------------------------------------------------

  if nargin < 1 || nargin > 4
      error('save_icesurface_results has wrong number of inputs!');
  end

  if ~isstruct(MC_results)
      error('MC_results must be a structure returned by run_icesurface.m.');
  end

  if nargin < 2 || isempty(input_name)
      input_name = 'inputData';
  end

  if nargin < 3 || isempty(out_dir)
      out_dir = 'Results';
  end

  if nargin < 4 || isempty(save_mode)
      save_mode = 'compact';
  end

  % Allow save_icesurface_results(MC_results,input_name,'full')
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
      [made_dir,msg] = mkdir(out_dir);
      if ~made_dir
          error(['Could not create output directory: ' out_dir '. ' msg]);
      end
  end


  % -----------------------------------------------------------------------
  % Build save metadata and descriptive output filename
  % -----------------------------------------------------------------------

  save_info = struct();

  save_info.created = datestr(now);
  save_info.model_type = get_field_default(MC_results,'model_type','icesurface');
  save_info.data_type = normalise_data_type_label(get_field_default(MC_results,'data_type','core'));
  save_info.input_name = input_name;
  save_info.save_mode = save_mode;
  save_info.model_interval = get_field_default(MC_results,'model_interval',[]);
  save_info.n_iterations = get_field_default(MC_results,'MC_iterations',get_field_default(MC_results,'n_iterations',[]));
  save_info.nuclides_modelled = get_field_default(MC_results,'nuclides_modelled',[]);
  save_info.ice_history_mode = get_field_default(MC_results,'ice_history_mode',get_field_default(MC_results,'cover_mode','iceSurface'));
  save_info.transect_type = get_field_default(MC_results,'transect_type',[]);
  save_info.start_time_bnds_ka = get_field_default(MC_results,'start_time_bnds',[]);
  save_info.time_dependent_scaling = get_nested_field_default(MC_results,{'fm_options','time_dependent_scaling'}, ...
      get_field_default(MC_results,'time_dependent_scaling',[]));

  input_info = normalise_input_names(input_name,save_info.data_type);

  nuclides = save_info.nuclides_modelled;
  if isempty(nuclides)
      nuclide_label = 'unknownNuclides';
  else
      nuclide_label = strjoin(cellstr(string(nuclides)),'_');
  end

  mode_label = safe_label(save_info.ice_history_mode);

  if ~isempty(save_info.model_interval)
      interval_label = ['int' num2str(save_info.model_interval) 'yr'];
  else
      interval_label = 'intUnknown';
  end

  if ~isempty(save_info.n_iterations)
      n_label = ['n' num2str(save_info.n_iterations)];
  else
      n_label = 'nUnknown';
  end

  if isequal(save_info.time_dependent_scaling,true) || isequal(save_info.time_dependent_scaling,1)
      scaling_label = 'TDSF';
  else
      scaling_label = 'fixedSF';
  end

  filename = ['IceSurface_' save_info.data_type '_' mode_label '_' ...
      safe_label(nuclide_label) '_' interval_label '_' n_label '_' ...
      scaling_label '_' datestr(now,'yyyymmdd_HHMMSS') '.mat'];

  save_info.filename = filename;
  save_info.out_dir = out_dir;
  save_info.filepath = fullfile(out_dir,filename);
  save_info.input_label = input_info.label;


  % -----------------------------------------------------------------------
  % Prepare output structure
  % -----------------------------------------------------------------------

  if strcmp(save_mode,'compact')
      MC_results_to_save = compact_MC_results(MC_results);
  else
      MC_results_to_save = MC_results;
  end

  MC_results_to_save.save_info = save_info;

  MC_results = MC_results_to_save;

  save(save_info.filepath,'MC_results','save_info','-v7.3');

  disp(['Saved IceSurface model results to ' save_info.filepath])

end


%% Helper functions

function value = get_field_default(s,field_name,default_value)

  if isstruct(s) && isfield(s,field_name) && ~isempty(s.(field_name))
      value = s.(field_name);
  else
      value = default_value;
  end

end


function value = get_nested_field_default(s,field_path,default_value)

  value = default_value;

  if ~isstruct(s)
      return
  end

  tmp = s;
  for i = 1:numel(field_path)
      if isstruct(tmp) && isfield(tmp,field_path{i})
          tmp = tmp.(field_path{i});
      else
          return
      end
  end

  if ~isempty(tmp)
      value = tmp;
  end

end


function data_type = normalise_data_type_label(data_type)

  if isstring(data_type), data_type = char(data_type); end
  if iscell(data_type), data_type = strjoin(cellfun(@char,data_type,'UniformOutput',false),'_'); end
  data_type = char(data_type);
  data_type = regexprep(data_type,'[^A-Za-z0-9_]+','_');

end


function input_info = normalise_input_names(input_name,data_type)

  input_info = struct();
  input_info.core = '';
  input_info.transect = '';
  input_info.label = '';

  if isstruct(input_name)
      if isfield(input_name,'core'), input_info.core = char(string(input_name.core)); end
      if isfield(input_name,'transect'), input_info.transect = char(string(input_name.transect)); end
      input_info.label = [input_info.core '_' input_info.transect];
  elseif iscell(input_name)
      if numel(input_name) >= 1, input_info.core = char(string(input_name{1})); end
      if numel(input_name) >= 2, input_info.transect = char(string(input_name{2})); end
      input_info.label = strjoin(cellfun(@(x) char(string(x)),input_name,'UniformOutput',false),'_');
  else
      input_info.label = char(string(input_name));
      if contains(lower(data_type),'transect')
          input_info.transect = input_info.label;
      else
          input_info.core = input_info.label;
      end
  end

  input_info.label = safe_label(input_info.label);

end


function label = safe_label(label)

  if isstring(label) || ischar(label)
      label = char(string(label));
  elseif isnumeric(label)
      label = num2str(label);
  else
      label = 'label';
  end

  label = regexprep(label,'\.[A-Za-z0-9]+$','');
  label = regexprep(label,'[^A-Za-z0-9_]+','_');
  label = regexprep(label,'_+','_');
  label = regexprep(label,'^_|_$','');

  if isempty(label)
      label = 'label';
  end

end


function out = compact_MC_results(in)

  out = in;

  heavy_fields = {'pp','sp10','sp14','sp26','sf10','sf14','sf26', ...
      'cp10','cp14','cp26','CC','CC_uncert','sp1026','sf1026','cp1026'};

  top_fields = {'core_data','transect_data'};

  for f = 1:numel(top_fields)
      if isfield(out,top_fields{f})
          out.(top_fields{f}) = strip_heavy_fields(out.(top_fields{f}),heavy_fields);
      end
  end

  bestfit_fields = {'bestfits_core','bestfits_transect','bestfits_combined'};

  for f = 1:numel(bestfit_fields)
      if isfield(out,bestfit_fields{f}) && isstruct(out.(bestfit_fields{f}))
          if isfield(out.(bestfit_fields{f}),'data')
              out.(bestfit_fields{f}).data = strip_heavy_fields(out.(bestfit_fields{f}).data,heavy_fields);
          end
      end
  end

end


function s = strip_heavy_fields(s,heavy_fields)

  if iscell(s)
      for i = 1:numel(s)
          s{i} = strip_heavy_fields(s{i},heavy_fields);
      end
      return
  end

  if isstruct(s)
      for h = 1:numel(heavy_fields)
          if isfield(s,heavy_fields{h})
              s = rmfield(s,heavy_fields{h});
          end
      end

      % Also strip nested sample arrays if present
      if isfield(s,'s')
          s.s = strip_heavy_fields(s.s,heavy_fields);
      end

      for i = 1:numel(s)
          % Struct arrays require element-wise nested stripping
          if isfield(s(i),'data')
              s(i).data = strip_heavy_fields(s(i).data,heavy_fields);
          end
      end
  end

end
