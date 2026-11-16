%
% fit = evaluate_model_fit(pred,data,fit_options)
%
% Shared formal fit evaluator for the cosmogenic ice-history model family.
%
% This function calculates chi-square, reduced chi-square, Gaussian log-
% likelihood and acceptance flags for predicted concentrations relative to
% measured concentrations. It is intentionally independent of the model
% family: DynamicPeriods, TimeSeries, OneStage and IceSurface engines can all
% call this function after predicted concentrations have been calculated.
%
% pred can be either:
%   pred.N10 / pred.N14 / pred.N26
% or:
%   pred.predN_10 / pred.predN_14 / pred.predN_26
%
% data is the cell array of sample structures used by the forward model.
%
% fit_options fields:
%   acceptance_mode
%       'sigma_box'    - accepted if residuals lie within sigma_level
%       'chi2'         - accepted if chi2 <= chi2_threshold
%       'reduced_chi2' - accepted if rchi2 <= reduced_chi2_threshold
%       'likelihood'   - accepted if logL >= logL_threshold
%
%   sigma_level
%       number of analytical sigmas used for sigma_box mode (default 1)
%
%   chi2_threshold
%       absolute chi-square threshold. If empty, uses n observations.
%
%   reduced_chi2_threshold
%       reduced chi-square threshold (default 1)
%
%   logL_threshold
%       Gaussian log-likelihood threshold. If empty, no likelihood-based
%       acceptance is assigned.
%
%   n_effective_params
%       number of effective fitted parameters. This is optional because most
%       model runs are forward Monte Carlo screening rather than formal
%       optimisation. If empty, reduced chi-square is reported as
%       chi2 / n_observations.
%
%   combine_mode
%       'all'  - all available observations for the requested group must pass
%       'any'  - at least one observation passes
%       'any2' - at least two observations pass
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function fit = evaluate_model_fit(pred,data,fit_options)

  if nargin < 3 || isempty(fit_options)
      fit_options = struct();
  end

  fit_options = normalise_fit_options(fit_options);

  % Extract predicted concentration vectors. Always return row vectors so
  % output dimensions are consistent.
  pred10 = get_pred_vector(pred,'N10','predN_10',numel(data));
  pred14 = get_pred_vector(pred,'N14','predN_14',numel(data));
  pred26 = get_pred_vector(pred,'N26','predN_26',numel(data));

  obs10 = NaN(1,numel(data)); sig10 = obs10;
  obs14 = obs10; sig14 = obs10;
  obs26 = obs10; sig26 = obs10;

  for ii = 1:numel(data)

      if isfield(data{ii},'nuclide10') && data{ii}.nuclide10 == 1 && ...
              isfield(data{ii},'N10') && isfield(data{ii},'dN10')
          obs10(ii) = data{ii}.N10;
          sig10(ii) = data{ii}.dN10;
      end

      if isfield(data{ii},'nuclide14') && data{ii}.nuclide14 == 1 && ...
              isfield(data{ii},'N14') && isfield(data{ii},'dN14')
          obs14(ii) = data{ii}.N14;
          sig14(ii) = data{ii}.dN14;
      end

      if isfield(data{ii},'nuclide26') && data{ii}.nuclide26 == 1 && ...
              isfield(data{ii},'N26') && isfield(data{ii},'dN26')
          obs26(ii) = data{ii}.N26;
          sig26(ii) = data{ii}.dN26;
      end
  end

  fit.N10 = eval_one_nuclide(pred10,obs10,sig10,fit_options);
  fit.N14 = eval_one_nuclide(pred14,obs14,sig14,fit_options);
  fit.N26 = eval_one_nuclide(pred26,obs26,sig26,fit_options);

  fit.N1014 = combine_groups({fit.N10,fit.N14},fit_options);
  fit.N1026 = combine_groups({fit.N10,fit.N26},fit_options);
  fit.all   = combine_groups({fit.N10,fit.N14,fit.N26},fit_options);

  fit.acceptance_mode = fit_options.acceptance_mode;
  fit.sigma_level = fit_options.sigma_level;
  fit.combine_mode = fit_options.combine_mode;

end


function opts = normalise_fit_options(opts)

  if ~isfield(opts,'acceptance_mode') || isempty(opts.acceptance_mode)
      opts.acceptance_mode = 'sigma_box';
  end
  opts.acceptance_mode = lower(char(opts.acceptance_mode));

  if ~isfield(opts,'sigma_level') || isempty(opts.sigma_level)
      opts.sigma_level = 1;
  end

  if ~isfield(opts,'chi2_threshold')
      opts.chi2_threshold = [];
  end

  if ~isfield(opts,'reduced_chi2_threshold') || isempty(opts.reduced_chi2_threshold)
      opts.reduced_chi2_threshold = 1;
  end

  if ~isfield(opts,'logL_threshold')
      opts.logL_threshold = [];
  end

  if ~isfield(opts,'n_effective_params')
      opts.n_effective_params = [];
  end

  if ~isfield(opts,'combine_mode') || isempty(opts.combine_mode)
      opts.combine_mode = 'all';
  end
  opts.combine_mode = lower(char(opts.combine_mode));

  if ~ismember(opts.acceptance_mode,{'sigma_box','chi2','reduced_chi2','likelihood'})
      error('acceptance_mode must be sigma_box, chi2, reduced_chi2 or likelihood.');
  end

  if ~ismember(opts.combine_mode,{'all','any','any2'})
      error('combine_mode must be all, any or any2.');
  end

end


function pred_vec = get_pred_vector(pred,field_a,field_b,n)

  pred_vec = NaN(1,n);

  if isstruct(pred) && isfield(pred,field_a)
      pred_vec = pred.(field_a);
  elseif isstruct(pred) && isfield(pred,field_b)
      pred_vec = pred.(field_b);
  end

  pred_vec = pred_vec(:)';

  if numel(pred_vec) < n
      pred_vec(end+1:n) = NaN;
  elseif numel(pred_vec) > n
      pred_vec = pred_vec(1:n);
  end

end


function out = eval_one_nuclide(pred,obs,sigma,opts)

  expected = isfinite(obs) & isfinite(sigma) & sigma > 0;
  valid = expected & isfinite(pred);
  incomplete = any(expected & ~isfinite(pred));
  resid_sigma = NaN(size(pred));
  resid_sigma(valid) = (pred(valid) - obs(valid)) ./ sigma(valid);

  sample_chi2 = resid_sigma .^ 2;
  n_obs = nnz(expected);

  if n_obs > 0 && ~incomplete
      chi2 = sum(sample_chi2(valid));
      logL = -0.5 .* sum(sample_chi2(valid) + log(2*pi.*sigma(valid).^2));
  else
      chi2 = NaN;
      logL = NaN;
  end

  if isempty(opts.n_effective_params)
      dof = n_obs;
  else
      dof = max(n_obs - opts.n_effective_params,1);
  end

  if n_obs > 0 && ~incomplete
      rchi2 = chi2 ./ dof;
  else
      rchi2 = NaN;
  end

  sample_accept_sigma = false(size(pred));
  sample_accept_sigma(valid) = abs(resid_sigma(valid)) <= opts.sigma_level;

  switch opts.acceptance_mode
      case 'sigma_box'
          accepted = ~incomplete && combine_boolean(sample_accept_sigma(expected),opts.combine_mode);

      case 'chi2'
          if isempty(opts.chi2_threshold)
              threshold = n_obs;
          else
              threshold = opts.chi2_threshold;
          end
          accepted = n_obs > 0 && ~incomplete && chi2 <= threshold;

      case 'reduced_chi2'
          accepted = n_obs > 0 && ~incomplete && rchi2 <= opts.reduced_chi2_threshold;

      case 'likelihood'
          accepted = n_obs > 0 && ~incomplete && ~isempty(opts.logL_threshold) && logL >= opts.logL_threshold;
  end

  out.pred = pred;
  out.obs = obs;
  out.sigma = sigma;
  out.valid = valid;
  out.residual_sigma = resid_sigma;
  out.sample_chi2 = sample_chi2;
  out.sample_accept_sigma = sample_accept_sigma;

  out.n_obs = n_obs;
  out.dof = dof;
  out.chi2 = chi2;
  out.rchi2 = rchi2;
  out.logL = logL;
  out.accepted = accepted;

end


function out = combine_groups(groups,opts)

  n_obs = 0;
  chi2 = 0;
  logL = 0;
  sample_accept = [];
  incomplete = false;

  for gg = 1:numel(groups)
      g = groups{gg};

      if g.n_obs > 0
          n_obs = n_obs + g.n_obs;
          chi2 = chi2 + g.chi2;
          logL = logL + g.logL;
          incomplete = incomplete || ~isfinite(g.chi2);
          sample_accept = [sample_accept, g.sample_accept_sigma(isfinite(g.obs) & isfinite(g.sigma) & g.sigma > 0)]; %#ok<AGROW>
      end
  end

  if n_obs == 0
      out.n_obs = 0;
      out.dof = 0;
      out.chi2 = NaN;
      out.rchi2 = NaN;
      out.logL = NaN;
      out.accepted = false;
      return
  end

  if isempty(opts.n_effective_params)
      dof = n_obs;
  else
      dof = max(n_obs - opts.n_effective_params,1);
  end

  out.n_obs = n_obs;
  out.dof = dof;
  if incomplete
      out.chi2 = NaN;
      out.rchi2 = NaN;
      out.logL = NaN;
      out.accepted = false;
      return
  end
  out.chi2 = chi2;
  out.rchi2 = chi2 ./ dof;
  out.logL = logL;

  switch opts.acceptance_mode
      case 'sigma_box'
          out.accepted = combine_boolean(sample_accept,opts.combine_mode);

      case 'chi2'
          if isempty(opts.chi2_threshold)
              threshold = n_obs;
          else
              threshold = opts.chi2_threshold;
          end
          out.accepted = chi2 <= threshold;

      case 'reduced_chi2'
          out.accepted = out.rchi2 <= opts.reduced_chi2_threshold;

      case 'likelihood'
          out.accepted = ~isempty(opts.logL_threshold) && out.logL >= opts.logL_threshold;
  end

end


function tf = combine_boolean(values,combine_mode)

  if isempty(values)
      tf = false;
      return
  end

  switch combine_mode
      case 'all'
          tf = all(values);
      case 'any'
          tf = any(values);
      case 'any2'
          tf = nnz(values) >= 2;
      otherwise
          error('Unsupported combine_mode.');
  end

end
