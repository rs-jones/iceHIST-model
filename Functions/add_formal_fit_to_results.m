%
% out = add_formal_fit_to_results(out,data,model_inputs)
%
% Adds formal chi-square, reduced chi-square, likelihood and accepted_* fields
% to a model-results structure using evaluate_model_fit.m.
%
% This function is intended to be called at the end of each model engine
% after predN_10, predN_14 and predN_26 have been filled.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function out = add_formal_fit_to_results(out,data,model_inputs)

  if nargin < 3 || isempty(model_inputs)
      model_inputs = struct();
  end

  fit_options = get_fit_options(model_inputs);

  % Determine number of scenarios from whichever prediction field exists
  pred_fields = {'predN_10','predN_14','predN_26'};
  n_iterations = [];

  for pf = 1:numel(pred_fields)
      if isfield(out,pred_fields{pf}) && ~isempty(out.(pred_fields{pf}))
          n_iterations = size(out.(pred_fields{pf}),1);
          break
      end
  end

  if isempty(n_iterations)
      return
  end

  % Preallocate main scalar fields
  field_suffix = {'10','14','26','1014','1026','all'};
  for fs = 1:numel(field_suffix)
      suffix = field_suffix{fs};
      out.(['chi2_' suffix]) = NaN(1,n_iterations);
      out.(['rchi2_' suffix]) = NaN(1,n_iterations);
      out.(['logL_' suffix]) = NaN(1,n_iterations);
      out.(['nobs_' suffix]) = NaN(1,n_iterations);
      out.(['accepted_' suffix]) = false(1,n_iterations);
  end

  % Aliases matching the older nuclide field naming convention
  out.accepted_N10 = false(1,n_iterations);
  out.accepted_N14 = false(1,n_iterations);
  out.accepted_N26 = false(1,n_iterations);

  for nn = 1:n_iterations

      pred = struct();

      if isfield(out,'predN_10')
          pred.N10 = out.predN_10(nn,:);
      end
      if isfield(out,'predN_14')
          pred.N14 = out.predN_14(nn,:);
      end
      if isfield(out,'predN_26')
          pred.N26 = out.predN_26(nn,:);
      end

      fit = evaluate_model_fit(pred,data,fit_options);

      out.chi2_10(nn) = fit.N10.chi2;
      out.chi2_14(nn) = fit.N14.chi2;
      out.chi2_26(nn) = fit.N26.chi2;
      out.chi2_1014(nn) = fit.N1014.chi2;
      out.chi2_1026(nn) = fit.N1026.chi2;
      out.chi2_all(nn) = fit.all.chi2;

      out.rchi2_10(nn) = fit.N10.rchi2;
      out.rchi2_14(nn) = fit.N14.rchi2;
      out.rchi2_26(nn) = fit.N26.rchi2;
      out.rchi2_1014(nn) = fit.N1014.rchi2;
      out.rchi2_1026(nn) = fit.N1026.rchi2;
      out.rchi2_all(nn) = fit.all.rchi2;

      out.logL_10(nn) = fit.N10.logL;
      out.logL_14(nn) = fit.N14.logL;
      out.logL_26(nn) = fit.N26.logL;
      out.logL_1014(nn) = fit.N1014.logL;
      out.logL_1026(nn) = fit.N1026.logL;
      out.logL_all(nn) = fit.all.logL;

      out.nobs_10(nn) = fit.N10.n_obs;
      out.nobs_14(nn) = fit.N14.n_obs;
      out.nobs_26(nn) = fit.N26.n_obs;
      out.nobs_1014(nn) = fit.N1014.n_obs;
      out.nobs_1026(nn) = fit.N1026.n_obs;
      out.nobs_all(nn) = fit.all.n_obs;

      out.accepted_10(nn) = fit.N10.accepted;
      out.accepted_14(nn) = fit.N14.accepted;
      out.accepted_26(nn) = fit.N26.accepted;
      out.accepted_N10(nn) = fit.N10.accepted;
      out.accepted_N14(nn) = fit.N14.accepted;
      out.accepted_N26(nn) = fit.N26.accepted;
      out.accepted_1014(nn) = fit.N1014.accepted;
      out.accepted_1026(nn) = fit.N1026.accepted;
      out.accepted_all(nn) = fit.all.accepted;

  end

  out.fit_options = fit_options;

end


function fit_options = get_fit_options(model_inputs)

  fit_options = struct();

  % Allow a nested fit_options structure, while also supporting direct
  % user-facing fields on inputsMC for convenience.
  if isfield(model_inputs,'fit_options') && isstruct(model_inputs.fit_options)
      fit_options = model_inputs.fit_options;
  end

  direct_fields = {'acceptance_mode','sigma_level','chi2_threshold', ...
      'reduced_chi2_threshold','logL_threshold','n_effective_params', ...
      'combine_mode'};

  for ii = 1:numel(direct_fields)
      f = direct_fields{ii};
      if isfield(model_inputs,f) && ~isempty(model_inputs.(f))
          fit_options.(f) = model_inputs.(f);
      end
  end

  % Defaults are applied inside evaluate_model_fit.m, but setting them here
  % makes the saved output easier to interpret.
  if ~isfield(fit_options,'acceptance_mode') || isempty(fit_options.acceptance_mode)
      fit_options.acceptance_mode = 'sigma_box';
  end
  if ~isfield(fit_options,'sigma_level') || isempty(fit_options.sigma_level)
      fit_options.sigma_level = 1;
  end
  if ~isfield(fit_options,'combine_mode') || isempty(fit_options.combine_mode)
      fit_options.combine_mode = 'all';
  end

end
