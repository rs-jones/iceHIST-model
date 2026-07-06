%
% scenario_result = evaluate_scenario_timeseries_core_transect(model_data,model_inputs,scenario_params,model_interval)
%
% Evaluates one explicit TimeSeries threshold/start-time scenario against
% both core and transect data using one shared time-series history.
%
% model_data can contain raw get_data/get_pars structures or already
% prepared model-data cell arrays:
%
%   model_data.core
%   model_data.transect
%
% The combined likelihood is the sum of the independent core and transect
% log-likelihoods, matching the combined MC TimeSeries wrapper.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function scenario_result = evaluate_scenario_timeseries_core_transect(model_data,model_inputs,scenario_params,model_interval)

  if nargin < 4 || isempty(model_interval)
      model_interval = 1000;
  end

  if nargin < 3 || isempty(scenario_params)
      error('scenario_params is required.');
  end

  if ~isstruct(model_data) || ~isfield(model_data,'core') || ~isfield(model_data,'transect')
      error('model_data must be a struct with fields .core and .transect.');
  end

  if ~isfield(model_inputs,'nuclides') || isempty(model_inputs.nuclides)
      model_inputs.nuclides = ["10Be","14C","26Al"];
  end

  % Prepare data only if the caller supplied full sample_data structures
  if iscell(model_data.core)
      core_data = model_data.core;
  else
      core_data = prepare_model_data_for_forward(model_data.core,model_inputs.nuclides);
  end

  if iscell(model_data.transect)
      transect_data = model_data.transect;
  else
      transect_data = prepare_model_data_for_forward(model_data.transect,model_inputs.nuclides);
  end

  % Use one shared rock-density fallback if the user did not specify one. This
  % mirrors the MC wrapper more closely than letting core and transect
  % evaluators infer separate defaults.
  if ~isfield(model_inputs,'rock_density') || isempty(model_inputs.rock_density)
      model_inputs.rock_density = infer_rock_density_from_data([core_data(:); transect_data(:)]);
  end

  core_result = evaluate_scenario_timeseries_core(core_data,model_inputs,scenario_params,model_interval);
  transect_result = evaluate_scenario_timeseries_transect(transect_data,model_inputs,scenario_params,model_interval);

  bestfits_combined = combine_core_transect_results_local(core_result.bestfits_core,transect_result.bestfits_transect);

  scenario_result = struct();
  scenario_result.model_family = 'timeseries';
  scenario_result.data_type = 'core_transect';
  scenario_result.scenario_params = scenario_params;
  scenario_result.driver = core_result.driver;
  scenario_result.bestfits_core = core_result.bestfits_core;
  scenario_result.bestfits_transect = transect_result.bestfits_transect;
  scenario_result.bestfits_combined = bestfits_combined;
  scenario_result.logL_all = get_scalar_field(bestfits_combined,'logL_all',NaN);
  scenario_result.logL_10 = get_scalar_field(bestfits_combined,'logL_10',NaN);
  scenario_result.logL_14 = get_scalar_field(bestfits_combined,'logL_14',NaN);
  scenario_result.logL_26 = get_scalar_field(bestfits_combined,'logL_26',NaN);
  scenario_result.chi2_all = get_scalar_field(bestfits_combined,'chi2_all',NaN);
  scenario_result.rchi2_all = get_scalar_field(bestfits_combined,'rchi2_all',NaN);
  scenario_result.accepted_all = get_scalar_field(bestfits_combined,'accepted_all',false);

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%% Local helpers %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function out = combine_core_transect_results_local(core,transect)

    out = struct();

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
            core_val = core.(field_name);
            transect_val = transect.(field_name);
            out.(field_name) = mean([core_val(:),transect_val(:)],2,'omitnan')';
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


function rho = infer_rock_density_from_data(data)

  dens = [];

  for ii = 1:numel(data)
      if isfield(data{ii},'density') && ~isempty(data{ii}.density)
          dens = [dens, data{ii}.density(:)'];
      end
  end

  dens = dens(~isnan(dens));

  if isempty(dens)
      rho = 2.7;
  else
      rho = median(dens);
  end

end


function value = get_scalar_field(s,field_name,default_value)

  value = default_value;

  if isfield(s,field_name) && ~isempty(s.(field_name))
      value = s.(field_name);
      value = value(1);
  end

end
