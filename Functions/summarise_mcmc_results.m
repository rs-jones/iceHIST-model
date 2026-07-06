%
% summary = summarise_mcmc_results(MCMC_results)
%
% Computes simple posterior summaries after burn-in for the MCMC prototype.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function summary = summarise_mcmc_results(MCMC_results)

  params = MCMC_results.chain.params;
  logPost = MCMC_results.chain.logPosterior;
  accepted = MCMC_results.chain.move_accepted;

  burnin = MCMC_results.mcmc_options.burnin;
  n_steps = size(params,1);
  n_chains = size(params,3);

  keep_idx = (burnin+1):n_steps;
  if isempty(keep_idx)
      keep_idx = 1:n_steps;
  end

  param_names = MCMC_results.param_names;
  n_params = numel(param_names);

  summary = struct();
  summary.burnin = burnin;
  summary.n_post_burnin_samples = numel(keep_idx) .* n_chains;
  summary.param_names = param_names;

  % Flatten parameter chains safely. The stored array is:
  %   step x parameter x chain
  % so it must be permuted before reshaping; otherwise MATLAB column-major
  % ordering mixes parameters between columns.
  flat_params = flatten_mcmc_params(MCMC_results,burnin);
  flat_logPost = reshape(logPost(keep_idx,:),[],1);

  for pp = 1:n_params

      x = flat_params(:,pp);
      x = x(~isnan(x));

      summary.parameters.(param_names{pp}).median = percentile_local(x,50);
      summary.parameters.(param_names{pp}).p2p5 = percentile_local(x,2.5);
      summary.parameters.(param_names{pp}).p16 = percentile_local(x,16);
      summary.parameters.(param_names{pp}).p84 = percentile_local(x,84);
      summary.parameters.(param_names{pp}).p97p5 = percentile_local(x,97.5);
      summary.parameters.(param_names{pp}).mean = mean(x);
      summary.parameters.(param_names{pp}).std = std(x);

  end

  for cc = 1:n_chains
      if n_steps > 1
          summary.acceptance_rate_by_chain(cc) = mean(accepted(2:end,cc));
      else
          summary.acceptance_rate_by_chain(cc) = NaN;
      end
  end

  summary.acceptance_rate_mean = mean(summary.acceptance_rate_by_chain,'omitnan');

  summary.acceptance_rate = summary.acceptance_rate_by_chain;
  summary.mean_acceptance_rate = summary.acceptance_rate_mean;

  finite_logpost = isfinite(flat_logPost);
  if any(finite_logpost)
      finite_idx = find(finite_logpost);
      [summary.best_logPosterior,tmp_idx] = max(flat_logPost(finite_idx));
      best_idx = finite_idx(tmp_idx);
  else
      [summary.best_logPosterior,best_idx] = max(flat_logPost);
  end
  summary.best_flat_index = best_idx;

  % Lightweight convergence / efficiency diagnostics. These are screening
  % metrics only; interpret them together with trace plots and model checks.
  try
      summary.diagnostics = compute_mcmc_diagnostics(MCMC_results,burnin);
  catch ME
      summary.diagnostics = create_empty_mcmc_diagnostics(ME.message);
      summary.diagnostics_error = ME.message;
  end

  % IceSurface-specific derived posterior summaries. These are saved with
  % MCMC_results so that reportable scientific quantities do not depend on
  % figure-generation side effects.
  if isfield(MCMC_results,'model_family') && strcmpi(MCMC_results.model_family,'icesurface')

      add_derived = true;
      if isfield(MCMC_results,'mcmc_options') && ...
              isfield(MCMC_results.mcmc_options,'add_derived_icesurface_summary') && ...
              ~isempty(MCMC_results.mcmc_options.add_derived_icesurface_summary)
          add_derived = logical(MCMC_results.mcmc_options.add_derived_icesurface_summary);
      end

      if add_derived
          try
              summary.derived_icesurface = summarise_icesurface_mcmc_derived(MCMC_results);
          catch ME
              summary.derived_icesurface = [];
              summary.derived_icesurface_error = ME.message;
          end
      end

  end

  % TimeSeries-specific derived posterior summaries
  if isfield(MCMC_results,'model_family') && strcmpi(MCMC_results.model_family,'timeseries')

      add_derived = true;
      if isfield(MCMC_results,'mcmc_options') && ...
              isfield(MCMC_results.mcmc_options,'add_derived_timeseries_summary') && ...
              ~isempty(MCMC_results.mcmc_options.add_derived_timeseries_summary)
          add_derived = logical(MCMC_results.mcmc_options.add_derived_timeseries_summary);
      end

      if add_derived
          try
              summary.derived_timeseries = summarise_timeseries_mcmc_derived(MCMC_results);
          catch ME
              summary.derived_timeseries = [];
              summary.derived_timeseries_error = ME.message;
          end
      end

  end

  % DynamicPeriods-specific derived posterior summaries
  if isfield(MCMC_results,'model_family') && any(strcmpi(MCMC_results.model_family,{'periods','dynamicperiods','dynamic_periods'}))

      add_derived = true;
      if isfield(MCMC_results,'mcmc_options') && ...
              isfield(MCMC_results.mcmc_options,'add_derived_periods_summary') && ...
              ~isempty(MCMC_results.mcmc_options.add_derived_periods_summary)
          add_derived = logical(MCMC_results.mcmc_options.add_derived_periods_summary);
      end

      if add_derived
          try
              summary.derived_periods = summarise_periods_mcmc_derived(MCMC_results);
          catch ME
              % Keep a struct-shaped placeholder so downstream validation,
              % plotting and interpretation code can report the failure
              % without triggering dot-indexing errors.
              summary.derived_periods = create_empty_periods_derived_summary(ME.message);
              summary.derived_periods_error = ME.message;
          end
      end

  end

  % Proposal-adaptation metadata, if present
  if isfield(MCMC_results,'chain') && isfield(MCMC_results.chain,'proposal_scale_final_by_chain')
      summary.final_proposal_scale_by_chain = MCMC_results.chain.proposal_scale_final_by_chain;
  end
  if isfield(MCMC_results,'mcmc_options') && isfield(MCMC_results.mcmc_options,'adapt_proposal')
      summary.proposal_adaptation_enabled = logical(MCMC_results.mcmc_options.adapt_proposal);
  end

end


function p = percentile_local(x,perc)

  if isempty(x)
      p = NaN;
      return
  end

  x = sort(x(:));
  n = numel(x);

  if n == 1
      p = x;
      return
  end

  pos = 1 + (perc/100) .* (n-1);
  lo = floor(pos);
  hi = ceil(pos);

  if lo == hi
      p = x(lo);
  else
      w = pos - lo;
      p = (1-w).*x(lo) + w.*x(hi);
  end

end



function diagnostics = create_empty_mcmc_diagnostics(error_message)

  if nargin < 1 || isempty(error_message)
      error_message = 'Unknown error while calculating MCMC diagnostics.';
  end

  diagnostics = struct();
  diagnostics.available = false;
  diagnostics.message = error_message;
  diagnostics.max_rhat = NaN;
  diagnostics.max_split_rhat = NaN;
  diagnostics.max_rhat_for_guidance = NaN;
  diagnostics.min_ess = NaN;
  diagnostics.min_ess_per_chain = NaN;
  diagnostics.parameter_table = table();
  diagnostics.notes = {['MCMC diagnostics could not be calculated: ' error_message]};

end


function derived = create_empty_periods_derived_summary(error_message)

  if nargin < 1 || isempty(error_message)
      error_message = 'Unknown error while calculating DynamicPeriods derived summaries.';
  end

  derived = struct();
  derived.available = false;
  derived.error = error_message;

  derived.n_samples_total = 0;
  derived.n_samples_summarised = 0;
  derived.sample_indices_used = [];

  derived.rounded_start_time_ka = empty_summary_struct();
  derived.exposure_duration_ka = empty_summary_struct();
  derived.burial_duration_ka = empty_summary_struct();
  derived.n_exposure_periods = empty_summary_struct();
  derived.n_burial_periods = empty_summary_struct();

  derived.raw = struct();
  derived.raw.rounded_start_time_ka = [];
  derived.raw.exposure_duration_ka = [];
  derived.raw.burial_duration_ka = [];
  derived.raw.n_exposure_periods = [];
  derived.raw.n_burial_periods = [];

  derived.exposure_duration_nonzero_fraction = NaN;
  derived.burial_duration_nonzero_fraction = NaN;
  derived.exposure_duration_all_zero = false;
  derived.burial_duration_all_zero = false;
  derived.transect_position_scaled_burial_fraction = false;

  derived.notes = {['DynamicPeriods derived posterior summaries could not be calculated: ' error_message]};

end


function out = empty_summary_struct()

  out = struct();
  out.n = 0;
  out.mean = NaN;
  out.std = NaN;
  out.p2p5 = NaN;
  out.p16 = NaN;
  out.median = NaN;
  out.p84 = NaN;
  out.p97p5 = NaN;

end

