%
% diagnostics = compute_mcmc_diagnostics(MCMC_results)
% diagnostics = compute_mcmc_diagnostics(MCMC_results,burnin)
%
% Computes lightweight convergence and efficiency diagnostics for the MCMC
% chains stored by the cosmogenic model suite.
%
% Diagnostics are deliberately conservative and dependency-free:
%   - classic R-hat;
%   - split R-hat;
%   - approximate effective sample size (ESS) from within-chain
%     autocorrelation;
%   - Monte Carlo standard error of the posterior mean.
%
% These diagnostics are useful screening checks, not proof of convergence.
% They should be interpreted alongside trace plots, posterior histograms,
% acceptance rates, parameter-bound checks and scientific plausibility.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function diagnostics = compute_mcmc_diagnostics(MCMC_results,burnin)

  if nargin < 2 || isempty(burnin)
      if isfield(MCMC_results,'mcmc_options') && isfield(MCMC_results.mcmc_options,'burnin')
          burnin = MCMC_results.mcmc_options.burnin;
      else
          burnin = 0;
      end
  end

  diagnostics = initialise_diagnostics();

  if ~isstruct(MCMC_results) || ~isfield(MCMC_results,'chain') || ...
          ~isfield(MCMC_results.chain,'params')
      diagnostics.message = 'No MCMC parameter chain was found.';
      return
  end

  params = MCMC_results.chain.params;

  if ~isnumeric(params) || isempty(params)
      diagnostics.message = 'MCMC parameter chain must be a non-empty numeric array.';
      return
  end

  n_steps = size(params,1);
  n_params = size(params,2);
  n_chains = size(params,3);

  if isfield(MCMC_results,'param_names') && ~isempty(MCMC_results.param_names)
      param_names = MCMC_results.param_names;
  else
      param_names = cell(1,n_params);
      for pp = 1:n_params
          param_names{pp} = ['param_' num2str(pp)];
      end
  end

  keep_idx = (burnin+1):n_steps;
  if isempty(keep_idx)
      keep_idx = 1:n_steps;
  end

  params_keep = params(keep_idx,:,:);
  n_keep = size(params_keep,1);

  diagnostics.available = true;
  diagnostics.message = '';
  diagnostics.burnin = burnin;
  diagnostics.n_steps = n_steps;
  diagnostics.n_chains = n_chains;
  diagnostics.n_params = n_params;
  diagnostics.n_post_burnin_per_chain = n_keep;
  diagnostics.param_names = param_names;

  diagnostics.rhat = NaN(1,n_params);
  diagnostics.split_rhat = NaN(1,n_params);
  diagnostics.ess_bulk = NaN(1,n_params);
  diagnostics.ess_per_chain = NaN(1,n_params);
  diagnostics.mcse_mean = NaN(1,n_params);
  diagnostics.posterior_mean = NaN(1,n_params);
  diagnostics.posterior_sd = NaN(1,n_params);
  diagnostics.n_finite_rows_used = zeros(1,n_params);

  for pp = 1:n_params

      x = reshape(params_keep(:,pp,:),n_keep,n_chains);

      % R-hat needs balanced finite rows across chains
      finite_rows = all(isfinite(x),2);
      x_balanced = x(finite_rows,:);

      diagnostics.n_finite_rows_used(pp) = size(x_balanced,1);

      if ~isempty(x_balanced)
          diagnostics.rhat(pp) = rhat_local(x_balanced);
          diagnostics.split_rhat(pp) = split_rhat_local(x_balanced);
          diagnostics.ess_bulk(pp) = ess_autocorr_local(x_balanced);
      end

      flat_x = x(:);
      flat_x = flat_x(isfinite(flat_x));

      if ~isempty(flat_x)
          diagnostics.posterior_mean(pp) = mean(flat_x);
          diagnostics.posterior_sd(pp) = std(flat_x);
      end

      if isfinite(diagnostics.ess_bulk(pp)) && diagnostics.ess_bulk(pp) > 0 && ...
              isfinite(diagnostics.posterior_sd(pp))
          diagnostics.mcse_mean(pp) = diagnostics.posterior_sd(pp) ./ sqrt(diagnostics.ess_bulk(pp));
          diagnostics.ess_per_chain(pp) = diagnostics.ess_bulk(pp) ./ max(n_chains,1);
      end

  end

  rhat_for_max = diagnostics.split_rhat;
  if all(~isfinite(rhat_for_max))
      rhat_for_max = diagnostics.rhat;
  end

  diagnostics.max_rhat = max_finite_or_nan(diagnostics.rhat);
  diagnostics.max_split_rhat = max_finite_or_nan(diagnostics.split_rhat);
  diagnostics.max_rhat_for_guidance = max_finite_or_nan(rhat_for_max);
  diagnostics.min_ess = min_finite_or_nan(diagnostics.ess_bulk);
  diagnostics.min_ess_per_chain = min_finite_or_nan(diagnostics.ess_per_chain);

  diagnostics.params_high_split_rhat_1p05 = param_names(finite_and_greater(diagnostics.split_rhat,1.05));
  diagnostics.params_high_split_rhat_1p10 = param_names(finite_and_greater(diagnostics.split_rhat,1.10));
  diagnostics.params_low_ess_100 = param_names(finite_and_less(diagnostics.ess_bulk,100));
  diagnostics.params_low_ess_400 = param_names(finite_and_less(diagnostics.ess_bulk,400));

  diagnostics.parameter_table = table( ...
      param_names(:), ...
      diagnostics.rhat(:), ...
      diagnostics.split_rhat(:), ...
      diagnostics.ess_bulk(:), ...
      diagnostics.ess_per_chain(:), ...
      diagnostics.mcse_mean(:), ...
      diagnostics.posterior_mean(:), ...
      diagnostics.posterior_sd(:), ...
      diagnostics.n_finite_rows_used(:), ...
      'VariableNames',{'parameter','rhat','split_rhat','ess_bulk','ess_per_chain','mcse_mean','posterior_mean','posterior_sd','n_finite_rows_used'});

  diagnostics.notes = {};
  diagnostics.notes{end+1} = 'R-hat and ESS are approximate diagnostics for screening MCMC behaviour, not proof of convergence.';
  diagnostics.notes{end+1} = 'Use trace plots and scientific sanity checks before interpreting posterior intervals.';
  if n_chains < 2
      diagnostics.notes{end+1} = 'R-hat cannot be calculated with fewer than two chains.';
  end
  if n_keep < 50
      diagnostics.notes{end+1} = 'Very few post-burn-in samples are available; R-hat and ESS will be unstable.';
  end

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%% Local helpers %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function diagnostics = initialise_diagnostics()

  diagnostics = struct();
  diagnostics.available = false;
  diagnostics.message = 'Diagnostics have not been calculated.';
  diagnostics.burnin = NaN;
  diagnostics.n_steps = NaN;
  diagnostics.n_chains = NaN;
  diagnostics.n_params = NaN;
  diagnostics.n_post_burnin_per_chain = NaN;
  diagnostics.param_names = {};
  diagnostics.rhat = [];
  diagnostics.split_rhat = [];
  diagnostics.ess_bulk = [];
  diagnostics.ess_per_chain = [];
  diagnostics.mcse_mean = [];
  diagnostics.posterior_mean = [];
  diagnostics.posterior_sd = [];
  diagnostics.max_rhat = NaN;
  diagnostics.max_split_rhat = NaN;
  diagnostics.max_rhat_for_guidance = NaN;
  diagnostics.min_ess = NaN;
  diagnostics.min_ess_per_chain = NaN;
  diagnostics.params_high_split_rhat_1p05 = {};
  diagnostics.params_high_split_rhat_1p10 = {};
  diagnostics.params_low_ess_100 = {};
  diagnostics.params_low_ess_400 = {};
  diagnostics.parameter_table = table();
  diagnostics.notes = {};

end


function rhat = rhat_local(x)

  [n,m] = size(x);

  if m < 2 || n < 2
      rhat = NaN;
      return
  end

  chain_means = mean(x,1);
  chain_vars = var(x,0,1);

  W = mean(chain_vars);
  B = n .* var(chain_means,0,2);

  if W == 0
      if B == 0
          rhat = 1;
      else
          rhat = Inf;
      end
      return
  end

  var_hat = ((n-1)./n) .* W + (B ./ n);
  rhat = sqrt(max(var_hat ./ W,0));

end


function split_rhat = split_rhat_local(x)

  [n,m] = size(x);

  if m < 2 || n < 4
      split_rhat = NaN;
      return
  end

  half_n = floor(n ./ 2);

  if half_n < 2
      split_rhat = NaN;
      return
  end

  x_first = x(1:half_n,:);
  x_second = x((n-half_n+1):n,:);

  x_split = [x_first x_second];

  split_rhat = rhat_local(x_split);

end


function ess = ess_autocorr_local(x)

  [n,m] = size(x);
  total_n = n .* m;

  if n < 3 || m < 1
      ess = NaN;
      return
  end

  if all(~isfinite(x(:)))
      ess = NaN;
      return
  end

  chain_means = mean(x,1);
  chain_vars = var(x,0,1);

  usable_chains = isfinite(chain_vars) & chain_vars > 0;

  if ~any(usable_chains)
      if max(x(:)) == min(x(:))
          ess = total_n;
      else
          ess = NaN;
      end
      return
  end

  max_lag = min(n-1,1000);
  rho = NaN(max_lag,1);

  for lag = 1:max_lag

      rho_lag = NaN(1,m);

      for cc = 1:m

          if ~usable_chains(cc)
              continue
          end

          xc = x(:,cc);
          mu = chain_means(cc);
          v = chain_vars(cc);

          a = xc(1:(n-lag)) - mu;
          b = xc((1+lag):n) - mu;

          rho_lag(cc) = sum(a .* b) ./ ((n-lag) .* v);

      end

      rho(lag) = mean(rho_lag(isfinite(rho_lag)));

      if ~isfinite(rho(lag))
          break
      end

  end

  % Initial-positive-sequence style truncation. This is intentionally simple
  % and robust for user-facing screening diagnostics.
  tau = 1;
  lag = 1;

  while lag <= max_lag && isfinite(rho(lag))

      if lag < max_lag && isfinite(rho(lag+1))
          pair_sum = rho(lag) + rho(lag+1);
          if pair_sum <= 0
              break
          end
          tau = tau + 2 .* pair_sum;
          lag = lag + 2;
      else
          if rho(lag) <= 0
              break
          end
          tau = tau + 2 .* rho(lag);
          break
      end

  end

  tau = max(tau,1);
  ess = total_n ./ tau;

  if isfinite(ess)
      ess = min(max(ess,1),total_n);
  end

end


function value = max_finite_or_nan(x)

  x = x(isfinite(x));
  if isempty(x)
      value = NaN;
  else
      value = max(x);
  end

end


function value = min_finite_or_nan(x)

  x = x(isfinite(x));
  if isempty(x)
      value = NaN;
  else
      value = min(x);
  end

end


function tf = finite_and_greater(x,threshold)

  tf = isfinite(x) & x > threshold;

end


function tf = finite_and_less(x,threshold)

  tf = isfinite(x) & x < threshold;

end
