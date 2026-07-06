%
% data_out = prepare_model_data_for_forward(sample_data,nuclides_to_model)
%
% Converts a get_data_101426/get_pars sample_data structure into the cell
% array of model-datum structures expected by the forward model engines.
%
% This is a standalone version of the preparation logic used inside the
% run_* wrappers. It is useful for scenario evaluators and MCMC, where a
% single explicit scenario needs to be evaluated without generating a full
% random Monte Carlo run.
%
% nuclides_to_model can be a string array/cell array such as:
%   ["10Be","14C","26Al"]
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function data_out = prepare_model_data_for_forward(sample_data,nuclides_to_model)

  if nargin < 1 || isempty(sample_data)
      error('sample_data is required.');
  end

  if nargin < 2 || isempty(nuclides_to_model)
      nuclides_to_model = ["10Be","14C","26Al"];
  end

  requested = lower(string(nuclides_to_model));
  model10 = any(strcmp(requested,"10be") | strcmp(requested,"be10") | strcmp(requested,"10"));
  model14 = any(strcmp(requested,"14c")  | strcmp(requested,"c14")  | strcmp(requested,"14"));
  model26 = any(strcmp(requested,"26al") | strcmp(requested,"al26") | strcmp(requested,"26"));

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

      % Optional metadata used by transect and ice-surface calculations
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

      % Copy nuclide-specific geometry and piece-name fields if present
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

  value = [];

  if isempty(values)
      return
  end

  if iscell(values)
      if numel(values) >= index
          value = values{index};
      end
  elseif isnumeric(values) || islogical(values)
      if isvector(values)
          if numel(values) >= index
              value = values(index);
          end
      elseif size(values,1) >= index
          value = values(index,:);
      end
  elseif isstring(values)
      if numel(values) >= index
          value = values(index);
      end
  end

end
