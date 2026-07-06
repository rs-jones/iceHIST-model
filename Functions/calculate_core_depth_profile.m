%
% profile = calculate_core_depth_profile(template_data,model_inputs,model_interval,depth_mid_cm)
% profile = calculate_core_depth_profile(...,'sample_thickness_cm',value)
%
% Calculates a continuous/synthetic core depth profile using the same core
% forward model used by the MC/MCMC engines. The function builds a set of
% thin synthetic core segments from one template model datum, evaluates the
% supplied model_inputs with a core model function, and returns predicted
% 10Be, 14C and 26Al concentrations as smooth depth-profile arrays.
%
% This is useful for figure generation and for plotting model-predicted
% depth profiles between measured core samples. It does not alter measured
% data or fit statistics. Dummy measured concentrations are assigned to the
% synthetic profile samples only so that the existing model engine can run
% through its standard output path.
%
% Required inputs:
%   template_data        cell array produced by prepare_model_data_for_forward
%   model_inputs         model input structure for a single deterministic run
%   model_interval       model interval in years
%   depth_mid_cm         vector of desired profile mid-depths in cm
%
% Optional name-value inputs:
%   sample_thickness_cm  thickness of synthetic depth bins, default 1 cm
%   model_function       function handle, default: onestage_core
%   nuclides             cell/string array, default: {'10Be','14C','26Al'}
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function profile = calculate_core_depth_profile(template_data,model_inputs,model_interval,depth_mid_cm,varargin)

  if nargin < 4
      error('calculate_core_depth_profile requires template_data, model_inputs, model_interval and depth_mid_cm.');
  end

  p = inputParser;
  p.addParameter('sample_thickness_cm',1,@(x) isnumeric(x) && isscalar(x) && x > 0);
  p.addParameter('model_function',@onestage_core);
  p.addParameter('nuclides',{'10Be','14C','26Al'});
  p.parse(varargin{:});

  sample_thickness_cm = p.Results.sample_thickness_cm;
  model_function = p.Results.model_function;
  requested_nuclides = lower(string(p.Results.nuclides));

  if ~iscell(template_data) || isempty(template_data)
      error('template_data must be a non-empty cell array of prepared core model data.');
  end

  template = select_template_for_requested_nuclides_local(template_data,requested_nuclides);

  if isempty(template)
      error('template_data does not contain a suitable non-empty model datum.');
  end

  depth_mid_cm = depth_mid_cm(:)';
  if any(~isfinite(depth_mid_cm)) || any(depth_mid_cm < 0)
      error('depth_mid_cm must contain finite non-negative depths.');
  end

  % Use a small synthetic sample interval around each requested midpoint.
  % If the midpoint is shallower than half the thickness, pin the top at 0.
  top_cm = max(0,depth_mid_cm - sample_thickness_cm ./ 2);
  bottom_cm = depth_mid_cm + sample_thickness_cm ./ 2;
  bad = bottom_cm <= top_cm;
  if any(bad)
      bottom_cm(bad) = top_cm(bad) + sample_thickness_cm;
  end

  rho = get_density_local(template,model_inputs);

  want10 = any(strcmp(requested_nuclides,'10be') | strcmp(requested_nuclides,'be10') | strcmp(requested_nuclides,'10'));
  want14 = any(strcmp(requested_nuclides,'14c')  | strcmp(requested_nuclides,'c14')  | strcmp(requested_nuclides,'14'));
  want26 = any(strcmp(requested_nuclides,'26al') | strcmp(requested_nuclides,'al26') | strcmp(requested_nuclides,'26'));

  can10 = want10 && has_prod_fields_local(template,'10');
  can14 = want14 && has_prod_fields_local(template,'14');

  % 26Al production shares the CRONUScalc 10Be/26Al computed-parameter
  % structure. For synthetic depth profiles, allow 26Al to be calculated
  % even if the measured input file did not contain 26Al concentrations.
  can26 = want26 && (has_prod_fields_local(template,'26') || has_prod_fields_local(template,'10'));

  n_depths = numel(depth_mid_cm);
  profile_data = cell(1,n_depths);

  for ii = 1:n_depths

      this_datum = template;

      this_datum.name = ['ProfileDepth_' num2str(ii,'%03d')];

      this_datum.top_z_cm = top_cm(ii);
      this_datum.bottom_z_cm = bottom_cm(ii);
      this_datum.top_z = top_cm(ii);
      this_datum.bottom_z = bottom_cm(ii);
      this_datum.thickness = bottom_cm(ii) - top_cm(ii);
      this_datum.thick = this_datum.thickness;
      this_datum.density = rho;

      this_datum.top_z_gcm2 = top_cm(ii) .* rho;
      this_datum.bottom_z_gcm2 = bottom_cm(ii) .* rho;

      % Keep nuclide-specific geometry consistent with the generic geometry.
      this_datum.top_z_gcm2_10 = this_datum.top_z_gcm2;
      this_datum.bottom_z_gcm2_10 = this_datum.bottom_z_gcm2;
      this_datum.top_z_gcm2_14 = this_datum.top_z_gcm2;
      this_datum.bottom_z_gcm2_14 = this_datum.bottom_z_gcm2;
      this_datum.top_z_gcm2_26 = this_datum.top_z_gcm2;
      this_datum.bottom_z_gcm2_26 = this_datum.bottom_z_gcm2;

      this_datum.weight10 = 1;
      this_datum.weight14 = 1;
      this_datum.weight26 = 1;

      this_datum.nuclide10 = double(can10);
      this_datum.nuclide14 = double(can14);
      this_datum.nuclide26 = double(can26);

      % If the template lacked explicit 26Al fields because 26Al was absent
      % from the measured dataset, re-use the 10Be/26Al production structures
      % under the field names expected by the generic forward model.
      if can26 && (~isfield(this_datum,'sf26') || ~isfield(this_datum,'cp26'))
          if isfield(this_datum,'sf10') && isfield(this_datum,'cp10')
              this_datum.sf26 = this_datum.sf10;
              this_datum.cp26 = this_datum.cp10;
          else
              error('Cannot construct synthetic 26Al profile: missing 10Be/26Al production fields.');
          end
      end

      if can26
          this_datum.cp26 = force_al26_production_local(this_datum.cp26);
      end

      % Dummy measured values are only used by the existing fit-output path.
      % They are not used as observations in this utility.
      this_datum.N10 = 1;
      this_datum.dN10 = 1;
      this_datum.N14 = 1;
      this_datum.dN14 = 1;
      this_datum.N26 = 1;
      this_datum.dN26 = 1;

      profile_data{ii} = this_datum;

  end

  run_inputs = remove_empty_optional_model_fields_local(model_inputs);
  run_inputs.suppress_progress = true;

  model_out = model_function(profile_data,run_inputs,model_interval,1,[]);

  profile = struct();
  profile.depth_mid_cm = depth_mid_cm;
  profile.top_z_cm = top_cm;
  profile.bottom_z_cm = bottom_cm;
  profile.sample_thickness_cm = sample_thickness_cm;
  profile.data = profile_data;
  profile.model_output = model_out;

  profile.N10 = extract_profile_prediction_local(model_out,'predN_10',n_depths);
  profile.N14 = extract_profile_prediction_local(model_out,'predN_14',n_depths);
  profile.N26 = extract_profile_prediction_local(model_out,'predN_26',n_depths);

  profile.available_nuclides = struct();
  profile.available_nuclides.N10 = can10;
  profile.available_nuclides.N14 = can14;
  profile.available_nuclides.N26 = can26;

end


function template = select_template_for_requested_nuclides_local(template_data,requested_nuclides)

  % Prefer a datum that contains the production fields needed for all requested
  % synthetic nuclides. Some measured example datasets do not contain every
  % nuclide in every sample, so simply taking the first datum can silently lose
  % 26Al or 14C in synthetic figure profiles.
  want10 = any(strcmp(requested_nuclides,'10be') | strcmp(requested_nuclides,'be10') | strcmp(requested_nuclides,'10'));
  want14 = any(strcmp(requested_nuclides,'14c')  | strcmp(requested_nuclides,'c14')  | strcmp(requested_nuclides,'14'));
  want26 = any(strcmp(requested_nuclides,'26al') | strcmp(requested_nuclides,'al26') | strcmp(requested_nuclides,'26'));

  best_template = [];
  best_score = -Inf;

  for jj = 1:numel(template_data)
      if isempty(template_data{jj})
          continue
      end

      candidate = template_data{jj};
      score = 0;

      if want10 && has_prod_fields_local(candidate,'10')
          score = score + 1;
      end
      if want14 && has_prod_fields_local(candidate,'14')
          score = score + 1;
      end
      if want26 && (has_prod_fields_local(candidate,'26') || has_prod_fields_local(candidate,'10'))
          score = score + 1;
      end

      if score > best_score
          best_score = score;
          best_template = candidate;
      end
  end

  template = best_template;

end


function cp = force_al26_production_local(cp)

  % prodz1026 returns NaN for 26Al when the CRONUScalc computed-parameter
  % structure has hasal == 0. That flag is tied to whether 26Al was measured
  % in the original spreadsheet, not whether synthetic 26Al can be predicted
  % for a demonstration profile. Enable it for synthetic 26Al calculations.
  if iscell(cp)
      for kk = 1:numel(cp)
          if isstruct(cp{kk}) && isfield(cp{kk},'hasal')
              cp{kk}.hasal = 1;
          end
      end
  elseif isstruct(cp)
      if isfield(cp,'hasal')
          cp.hasal = 1;
      end
  end

end


function tf = has_prod_fields_local(template,nuclide_key)

  switch lower(char(nuclide_key))
      case {'10','10be','be10'}
          tf = isfield(template,'sf10') && isfield(template,'cp10');
      case {'14','14c','c14'}
          tf = isfield(template,'sf14') && isfield(template,'cp14');
      case {'26','26al','al26'}
          tf = isfield(template,'sf26') && isfield(template,'cp26');
      otherwise
          tf = false;
  end

end


function rho = get_density_local(template,model_inputs)

  rho = [];

  if isfield(template,'density') && ~isempty(template.density)
      rho = template.density;
      if numel(rho) > 1
          rho = rho(1);
      end
  end

  if isempty(rho) || ~isfinite(rho) || rho <= 0
      if isfield(model_inputs,'rock_density') && ~isempty(model_inputs.rock_density)
          rho = model_inputs.rock_density;
      elseif isfield(model_inputs,'density_rock') && ~isempty(model_inputs.density_rock)
          rho = model_inputs.density_rock;
      elseif isfield(model_inputs,'core_density') && ~isempty(model_inputs.core_density)
          rho = model_inputs.core_density;
      else
          rho = 2.7;
      end
  end

end


function s = remove_empty_optional_model_fields_local(s)

  optional_fields = { ...
      'rand_startexpo', ...
      'rand_snow_depth', ...
      'rand_subaerial_ero', ...
      'rand_subglacial_ero', ...
      'rand_inheritance10', ...
      'rand_inheritance14', ...
      'rand_inheritance26'};

  for ii = 1:numel(optional_fields)
      f = optional_fields{ii};
      if isfield(s,f) && isempty(s.(f))
          s = rmfield(s,f);
      end
  end

end


function vals = extract_profile_prediction_local(model_out,field_name,n_depths)

  vals = NaN(1,n_depths);

  if isfield(model_out,field_name) && ~isempty(model_out.(field_name))
      raw = model_out.(field_name);
      if size(raw,1) >= 1
          n = min(n_depths,size(raw,2));
          vals(1:n) = raw(1,1:n);
      end
  end

end
