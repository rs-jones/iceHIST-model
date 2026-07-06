%
% scenario_result = evaluate_scenario_periods_core_transect(model_data,model_inputs,scenario_params,model_interval)
%
% Evaluates one explicit DynamicPeriods scenario against combined
% core + transect data for the MCMC layer. This is the single-scenario
% analogue of one row from:
%
%   run_periods("core_transect",...)
%
% One shared DynamicPeriods history is evaluated for both datasets, and the
% combined likelihood is the sum of the independent core and transect
% likelihoods.
%
% model_data must contain:
%   model_data.core
%   model_data.transect
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function scenario_result = evaluate_scenario_periods_core_transect(model_data,model_inputs,scenario_params,model_interval)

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

  if ~isfield(model_inputs,'expo_mids') || isempty(model_inputs.expo_mids)
      error('DynamicPeriods core+transect MCMC requires model_inputs.expo_mids.');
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

  % Match the MC wrapper's combined-density behaviour where possible. If the
  % caller has supplied a rock density explicitly, preserve it.
  if ~isfield(model_inputs,'rock_density') || isempty(model_inputs.rock_density)
      model_inputs.rock_density = infer_rock_density_from_data([core_data(:); transect_data(:)]);
  end

  model_inputs.core_density = get_field_default(model_inputs,'core_density',model_inputs.rock_density);
  model_inputs.transect_density = get_field_default(model_inputs,'transect_density',model_inputs.rock_density);

  % Evaluate the same sampled scenario against the two datasets
  best_core_result = evaluate_scenario_periods_core(core_data,model_inputs,scenario_params,model_interval);
  best_transect_result = evaluate_scenario_periods_transect(transect_data,model_inputs,scenario_params,model_interval);

  bestfits_core = best_core_result.bestfits_core;
  bestfits_transect = best_transect_result.bestfits_transect;
  bestfits_combined = combine_core_transect_results_local(bestfits_core,bestfits_transect);

  scenario_result = struct();
  scenario_result.model_family = 'periods';
  scenario_result.data_type = 'core_transect';
  scenario_result.scenario_params = scenario_params;
  scenario_result.bestfits_core = bestfits_core;
  scenario_result.bestfits_transect = bestfits_transect;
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

    out.model_type = 'periods';
    out.data_type = 'core_transect';
    out.rule = 'available datasets must be consistent';
    out.source = 'core_and_transect';

    out.core_has_N10 = result_has_nuclide(core,'predN_10');
    out.core_has_N14 = result_has_nuclide(core,'predN_14');
    out.core_has_N26 = result_has_nuclide(core,'predN_26');

    out.transect_has_N10 = result_has_nuclide(transect,'predN_10');
    out.transect_has_N14 = result_has_nuclide(transect,'predN_14');
    out.transect_has_N26 = result_has_nuclide(transect,'predN_26');

    n_iterations = 1;

    out.consistent_N10 = combine_consistency( ...
        get_result_field(core,'consistent_N10',n_iterations,false), out.core_has_N10, ...
        get_result_field(transect,'consistent_N10',n_iterations,false), out.transect_has_N10);

    out.consistent_N14 = combine_consistency( ...
        get_result_field(core,'consistent_N14',n_iterations,false), out.core_has_N14, ...
        get_result_field(transect,'consistent_N14',n_iterations,false), out.transect_has_N14);

    out.consistent_N26 = combine_consistency( ...
        get_result_field(core,'consistent_N26',n_iterations,false), out.core_has_N26, ...
        get_result_field(transect,'consistent_N26',n_iterations,false), out.transect_has_N26);

    out.consistent_1014 = out.consistent_N10 & out.consistent_N14;
    out.consistent_1026 = out.consistent_N10 & out.consistent_N26;

    out.consistent_10 = out.consistent_N10;
    out.consistent_14 = out.consistent_N14;
    out.consistent_26 = out.consistent_N26;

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
        else
            out.(afield) = false;
        end
    end

    out.accepted_N10 = out.accepted_10;
    out.accepted_N14 = out.accepted_14;
    out.accepted_N26 = out.accepted_26;

    misfit_fields = {'misfit_N10','misfit_N14','misfit_N26', ...
                     'misfit_10','misfit_14','misfit_26','misfit_1014','misfit_1026', ...
                     'misfit_1014ratio','misfit_1026ratio', ...
                     'rChi2_10','rChi2_14','rChi2_26','rChi2_1014','rChi2_1026', ...
                     'rChi2_1014ratio','rChi2_1026ratio'};
    for f = 1:numel(misfit_fields)
        field_name = misfit_fields{f};
        out.(field_name) = mean_available_results( ...
            get_result_field(core,field_name,n_iterations,NaN), ...
            get_result_field(transect,field_name,n_iterations,NaN));
    end

    additive_fields = {'chi2_10','chi2_14','chi2_26','chi2_1014','chi2_1026','chi2_all', ...
                       'logL_10','logL_14','logL_26','logL_1014','logL_1026','logL_all', ...
                       'nobs_10','nobs_14','nobs_26','nobs_1014','nobs_1026','nobs_all'};
    for f = 1:numel(additive_fields)
        field_name = additive_fields{f};
        out.(field_name) = sum_available_results( ...
            get_result_field(core,field_name,n_iterations,NaN), ...
            get_result_field(transect,field_name,n_iterations,NaN));
    end

    rchi2_fields = {'rchi2_10','rchi2_14','rchi2_26','rchi2_1014','rchi2_1026','rchi2_all'};
    for f = 1:numel(rchi2_fields)
        field_name = rchi2_fields{f};
        out.(field_name) = mean_available_results( ...
            get_result_field(core,field_name,n_iterations,NaN), ...
            get_result_field(transect,field_name,n_iterations,NaN));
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


function rho = infer_rock_density_from_data(data)

  dens = [];

  for ii = 1:numel(data)
      if isfield(data{ii},'density') && ~isempty(data{ii}.density)
          dens = [dens, data{ii}.density(:)']; %#ok<AGROW>
      end
  end

  dens = dens(~isnan(dens));

  if isempty(dens)
      rho = 2.7;
  else
      rho = mean(dens,'omitnan');
  end

end


function value = get_scalar_field(s,field_name,default_value)

  value = default_value;

  if isfield(s,field_name) && ~isempty(s.(field_name))
      value = s.(field_name);
      value = value(1);
  end

end


function value = get_field_default(s,field_name,default_value)

  value = default_value;
  if isstruct(s) && isfield(s,field_name) && ~isempty(s.(field_name))
      value = s.(field_name);
  end

end
