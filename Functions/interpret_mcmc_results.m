%
% guidance = interpret_mcmc_results(results)
% guidance = interpret_mcmc_results(results,display_output)
%
% Prints and returns practical guidance for probabilistic model outputs.
%
% Supported result objects:
%   - true MCMC outputs from run_mcmc / run_mcmc_*;
%   - likelihood-weighted imported IceSurface ensemble outputs from
%     evaluate_imported_icesurface_ensemble.
%
% For MCMC results, the guidance focuses on:
%   - acceptance rate;
%   - chain length / burn-in;
%   - finite posterior values;
%   - approximate split R-hat and effective sample size (ESS);
%   - parameters piling up near prior bounds;
%   - model-family-specific notes.
%
% For imported ensemble weighting, acceptance-rate and proposal diagnostics
% do not apply. The guidance instead reports posterior-weight concentration,
% effective number of weighted histories, and interpretation notes.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function guidance = interpret_mcmc_results(results,display_output)

  if nargin < 2 || isempty(display_output)
      display_output = true;
  end

  if ~isstruct(results)
      error('Input results must be a structure.');
  end

  if is_likelihood_weighted_ensemble(results)
      guidance = interpret_imported_ensemble_results(results,display_output);
      return
  end

  guidance = initialise_guidance();
  guidance.analysis_type = 'mcmc';
  guidance.model_family = get_char_field(results,'model_family','unknown');
  guidance.data_type = get_char_field(results,'data_type','unknown');

  % -----------------------------------------------------------------------
  % Extract basic settings
  % -----------------------------------------------------------------------
  if isfield(results,'mcmc_options')
      opts = results.mcmc_options;
  else
      opts = struct();
  end

  if isfield(opts,'n_steps')
      n_steps = opts.n_steps;
  elseif isfield(results,'chain') && isfield(results.chain,'params')
      n_steps = size(results.chain.params,1);
  else
      n_steps = NaN;
  end

  if isfield(opts,'n_chains')
      n_chains = opts.n_chains;
  elseif isfield(results,'chain') && isfield(results.chain,'params')
      n_chains = size(results.chain.params,3);
  else
      n_chains = NaN;
  end

  if isfield(opts,'burnin')
      burnin = opts.burnin;
  else
      burnin = 0;
  end

  guidance.n_steps = n_steps;
  guidance.n_chains = n_chains;
  guidance.burnin = burnin;

  guidance.messages{end+1} = ['MCMC mode: ' guidance.model_family ' / ' guidance.data_type '.'];

  % -----------------------------------------------------------------------
  % Acceptance rate diagnostics
  % -----------------------------------------------------------------------
  acc_by_chain = [];
  acc_mean = NaN;

  if isfield(results,'summary')
      if isfield(results.summary,'acceptance_rate_by_chain')
          acc_by_chain = results.summary.acceptance_rate_by_chain;
      elseif isfield(results.summary,'acceptance_rate')
          acc_by_chain = results.summary.acceptance_rate;
      end
      if isfield(results.summary,'acceptance_rate_mean')
          acc_mean = results.summary.acceptance_rate_mean;
      elseif ~isempty(acc_by_chain)
          acc_mean = mean(acc_by_chain,'omitnan');
      end
  end

  if isempty(acc_by_chain) && isfield(results,'chain') && isfield(results.chain,'move_accepted')
      accepted = results.chain.move_accepted;
      if size(accepted,1) > 1
          acc_by_chain = mean(accepted(2:end,:),1);
          acc_mean = mean(acc_by_chain,'omitnan');
      end
  end

  guidance.acceptance_rate_by_chain = acc_by_chain;
  guidance.acceptance_rate_mean = acc_mean;

  if isfield(results,'summary') && isfield(results.summary,'final_proposal_scale_by_chain')
      guidance.final_proposal_scale_by_chain = results.summary.final_proposal_scale_by_chain;
  else
      guidance.final_proposal_scale_by_chain = [];
  end

  if isfield(results,'summary') && isfield(results.summary,'proposal_adaptation_enabled')
      guidance.proposal_adaptation_enabled = results.summary.proposal_adaptation_enabled;
  elseif isfield(opts,'adapt_proposal')
      guidance.proposal_adaptation_enabled = logical(opts.adapt_proposal);
  else
      guidance.proposal_adaptation_enabled = false;
  end

  if guidance.proposal_adaptation_enabled
      guidance.messages{end+1} = 'Proposal adaptation was enabled during burn-in; post-burn-in samples use the final adapted proposal scale.';
  end

  if isfinite(acc_mean)

      if acc_mean < 0.05

          guidance.warnings{end+1} = ['Mean acceptance rate is very low (' num2str(acc_mean,'%.3f') ').'];
          guidance.suggestions{end+1} = ['Consider reducing mcmc_options.proposal_scale or proposal_fraction, ' ...
              'tightening unrealistic parameter bounds, or checking whether the model can fit the data at all.'];

      elseif acc_mean < 0.15

          guidance.warnings{end+1} = ['Mean acceptance rate is low (' num2str(acc_mean,'%.3f') ').'];
          guidance.suggestions{end+1} = ['Chains may move slowly. Consider lowering proposal_scale/proposal_fraction, ' ...
              'or use MC results to choose narrower but scientifically justified bounds.'];

      elseif acc_mean > 0.75

          guidance.warnings{end+1} = ['Mean acceptance rate is high (' num2str(acc_mean,'%.3f') ').'];
          guidance.suggestions{end+1} = ['Proposal steps may be too small. Consider increasing proposal_scale/proposal_fraction ' ...
              'so chains explore parameter space more efficiently.'];

      else

          guidance.messages{end+1} = ['Mean acceptance rate is ' num2str(acc_mean,'%.3f') ...
              ', which is reasonable for a first random-walk MCMC diagnostic.'];

      end

  else

      guidance.warnings{end+1} = 'Could not determine MCMC acceptance rate.';

  end

  if ~isempty(acc_by_chain)
      low_chains = find(acc_by_chain < 0.10);
      very_low_chains = find(acc_by_chain < 0.05);
      high_chains = find(acc_by_chain > 0.75);

      if ~isempty(very_low_chains)
          guidance.warnings{end+1} = ['One or more chains has very low acceptance (<0.05): chain(s) ' ...
              integer_list(very_low_chains) '.'];
      elseif ~isempty(low_chains)
          guidance.warnings{end+1} = ['One or more chains has low acceptance (<0.10): chain(s) ' ...
              integer_list(low_chains) '.'];
      end

      if ~isempty(high_chains)
          guidance.warnings{end+1} = ['One or more chains has high acceptance (>0.75): chain(s) ' ...
              integer_list(high_chains) '.'];
      end
  end


  % -----------------------------------------------------------------------
  % Convergence / efficiency diagnostics
  % -----------------------------------------------------------------------
  diagnostics = [];

  if isfield(results,'summary') && isfield(results.summary,'diagnostics')
      diagnostics = results.summary.diagnostics;
  else
      try
          diagnostics = compute_mcmc_diagnostics(results,burnin);
      catch ME
          diagnostics = [];
          guidance.warnings{end+1} = ['MCMC convergence diagnostics could not be calculated: ' ME.message];
      end
  end

  guidance.diagnostics = diagnostics;
  guidance.max_split_rhat = NaN;
  guidance.min_ess = NaN;

  if isstruct(diagnostics) && isfield(diagnostics,'available') && diagnostics.available

      if isfield(diagnostics,'max_rhat_for_guidance')
          guidance.max_split_rhat = diagnostics.max_rhat_for_guidance;
      elseif isfield(diagnostics,'max_split_rhat')
          guidance.max_split_rhat = diagnostics.max_split_rhat;
      end

      if isfield(diagnostics,'min_ess')
          guidance.min_ess = diagnostics.min_ess;
      end

      if isfinite(guidance.max_split_rhat)

          if guidance.max_split_rhat > 1.20
              guidance.warnings{end+1} = ['At least one parameter has poor between-chain agreement (max split R-hat = ' ...
                  num2str(guidance.max_split_rhat,'%.3f') ').'];
              guidance.suggestions{end+1} = 'Run longer chains, use more chains, inspect trace plots, and consider narrower scientifically justified bounds or better proposal tuning.';
          elseif guidance.max_split_rhat > 1.10
              guidance.warnings{end+1} = ['At least one parameter has elevated split R-hat (' ...
                  num2str(guidance.max_split_rhat,'%.3f') ').'];
              guidance.suggestions{end+1} = 'Do not treat posterior intervals as final until chains mix more consistently.';
          elseif guidance.max_split_rhat > 1.05
              guidance.messages{end+1} = ['Maximum split R-hat is ' num2str(guidance.max_split_rhat,'%.3f') ...
                  '; this is close but should still be checked against trace plots.'];
          else
              guidance.messages{end+1} = ['Maximum split R-hat is ' num2str(guidance.max_split_rhat,'%.3f') '.'];
          end

      elseif isfinite(n_chains) && n_chains < 2

          guidance.messages{end+1} = 'R-hat was not calculated because fewer than two chains were run.';

      end

      if isfinite(guidance.min_ess)

          if guidance.min_ess < 100
              guidance.warnings{end+1} = ['Minimum approximate ESS is low (' num2str(guidance.min_ess,'%.0f') ').'];
              guidance.suggestions{end+1} = 'Use longer chains and inspect autocorrelation/trace behaviour before reporting posterior intervals.';
          elseif guidance.min_ess < 400
              guidance.messages{end+1} = ['Minimum approximate ESS is modest (' num2str(guidance.min_ess,'%.0f') ...
                  '); acceptable for diagnostics but usually low for publication-quality summaries.'];
          else
              guidance.messages{end+1} = ['Minimum approximate ESS is ' num2str(guidance.min_ess,'%.0f') '.'];
          end

      end

      if isfield(diagnostics,'params_high_split_rhat_1p10') && ~isempty(diagnostics.params_high_split_rhat_1p10)
          guidance.suggestions{end+1} = ['Parameters with split R-hat > 1.10: ' ...
              strjoin_local(diagnostics.params_high_split_rhat_1p10,', ') '.'];
      end

      if isfield(diagnostics,'params_low_ess_100') && ~isempty(diagnostics.params_low_ess_100)
          guidance.suggestions{end+1} = ['Parameters with approximate ESS < 100: ' ...
              strjoin_local(diagnostics.params_low_ess_100,', ') '.'];
      end

  elseif isstruct(diagnostics) && isfield(diagnostics,'message') && ~isempty(diagnostics.message)

      guidance.messages{end+1} = ['MCMC diagnostics unavailable: ' diagnostics.message];

  end


  guidance = add_model_specific_mcmc_guidance(guidance,results,opts);

  % -----------------------------------------------------------------------
  % Chain length / burn-in diagnostics
  % -----------------------------------------------------------------------
  if isfinite(n_steps)

      if n_steps < 300
          guidance.warnings{end+1} = ['This is a very short MCMC run (' num2str(n_steps) ' steps).'];
          guidance.suggestions{end+1} = 'Use it only as a code smoke test, not for final inference.';
      elseif n_steps < 2000
          guidance.messages{end+1} = ['This is a short diagnostic MCMC run (' num2str(n_steps) ' steps).'];
          guidance.suggestions{end+1} = 'For publication inference, run longer chains and check convergence.';
      end

      if burnin >= n_steps
          guidance.warnings{end+1} = 'Burn-in is greater than or equal to the number of MCMC steps.';
      elseif burnin < 0.1 .* n_steps
          guidance.messages{end+1} = 'Burn-in is less than 10% of the chain length. This may be fine for tests but should be checked in trace plots.';
      end

  end

  if isfinite(n_chains) && n_chains < 3
      guidance.messages{end+1} = ['Only ' num2str(n_chains) ' chain(s) were run.'];
      guidance.suggestions{end+1} = 'For stronger convergence checks, use at least 3-4 independent chains.';
  end

  % -----------------------------------------------------------------------
  % Finite posterior diagnostics
  % -----------------------------------------------------------------------
  if isfield(results,'chain') && isfield(results.chain,'logPosterior')
      lp = results.chain.logPosterior;
      finite_frac = sum(isfinite(lp(:))) ./ numel(lp);
      guidance.finite_logposterior_fraction = finite_frac;

      if finite_frac < 0.5
          guidance.warnings{end+1} = ['Only ' num2str(100.*finite_frac,'%.1f') ...
              '% of stored log-posterior values are finite.'];
          guidance.suggestions{end+1} = ['Check parameter bounds, duration constraints, and whether many proposed scenarios ' ...
              'produce invalid model histories.'];
      end
  end

  % -----------------------------------------------------------------------
  % Parameter bound diagnostics
  % -----------------------------------------------------------------------
  if isfield(results,'param_schema') && ~isempty(results.param_schema)
      try
          [P,pnames] = flatten_mcmc_params(results);
          schema = results.param_schema;

          if ~isempty(P) && ~isempty(schema)

              for pp = 1:numel(pnames)

                  x = P(:,pp);
                  x = x(isfinite(x));
                  if isempty(x)
                      continue
                  end

                  this_schema = schema(strcmp({schema.name},pnames{pp}));
                  if isempty(this_schema) || ~isfield(this_schema,'bounds') || isempty(this_schema.bounds)
                      continue
                  end

                  b = this_schema(1).bounds;
                  if numel(b) ~= 2 || any(~isfinite(b)) || b(2) <= b(1)
                      continue
                  end

                  width = b(2) - b(1);
                  q = prctile(x,[2.5 50 97.5]);

                  near_lower = (q(1) - b(1)) < 0.05 .* width;
                  near_upper = (b(2) - q(3)) < 0.05 .* width;

                  if near_lower
                      guidance.parameter_bound_notes{end+1} = [pnames{pp} ...
                          ' posterior is close to the lower bound. Consider whether the lower bound is scientifically justified.'];
                  end

                  if near_upper
                      guidance.parameter_bound_notes{end+1} = [pnames{pp} ...
                          ' posterior is close to the upper bound. Consider whether the upper bound is scientifically justified.'];
                  end

              end

          end

      catch
          guidance.parameter_bound_notes{end+1} = 'Parameter-bound diagnostics could not be calculated.';
      end
  else
      guidance.parameter_bound_notes{end+1} = 'Parameter-bound diagnostics could not be calculated because no MCMC parameter schema was found.';
  end

  % -----------------------------------------------------------------------
  % Print user-facing guidance
  % -----------------------------------------------------------------------
  if display_output

      fprintf('\nMCMC interpretation guidance\n')
      fprintf('----------------------------\n')
      fprintf('Mode: %s / %s\n',guidance.model_family,guidance.data_type)

      if isfinite(acc_mean)
          fprintf('Mean acceptance rate: %.3f\n',acc_mean)
      end
      if ~isempty(acc_by_chain)
          fprintf('Acceptance rate by chain: ')
          fprintf('%.3f ',acc_by_chain)
          fprintf('\n')
      end
      if isfinite(n_steps) && isfinite(n_chains)
          fprintf('Chains: %d; steps per chain: %d; burn-in: %d\n',n_chains,n_steps,burnin)
      end
      if ~isempty(guidance.final_proposal_scale_by_chain)
          fprintf('Final proposal scale by chain: ')
          fprintf('%.3g ',guidance.final_proposal_scale_by_chain)
          fprintf('\n')
      end
      if isfield(guidance,'max_split_rhat') && isfinite(guidance.max_split_rhat)
          fprintf('Max split R-hat: %.3f\n',guidance.max_split_rhat)
      end
      if isfield(guidance,'min_ess') && isfinite(guidance.min_ess)
          fprintf('Minimum approximate ESS: %.1f\n',guidance.min_ess)
      end

      print_cell_block('Messages',guidance.messages);
      print_cell_block('Warnings',guidance.warnings);
      print_cell_block('Suggestions',guidance.suggestions);
      print_cell_block('Parameter-bound notes',guidance.parameter_bound_notes);

      fprintf('\nInterpretation notes:\n')
      fprintf('  - Short MCMC runs are useful for checking code behaviour, not final inference.\n')
      fprintf('  - Use trace plots to check whether chains mix and explore similar regions.\n')
      fprintf('  - Split R-hat and ESS are screening diagnostics, not guarantees of convergence.\n')
      fprintf('  - Posterior intervals depend on the chosen model, priors/bounds, likelihood and data uncertainties.\n')
      fprintf('  - Compare MCMC posteriors against MC scenario-screening results where possible.\n\n')

  end

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%% Local helpers %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function tf = is_likelihood_weighted_ensemble(results)

  tf = false;

  if isfield(results,'analysis_type') && ...
          strcmpi(char(results.analysis_type),'likelihood_weighted_imported_ensemble')
      tf = true;
      return
  end

  if isfield(results,'posterior_weight') && isfield(results,'ranked_table') && ...
          isfield(results,'member_table')
      tf = true;
  end

end


function guidance = interpret_imported_ensemble_results(ensemble_results,display_output)

  guidance = initialise_guidance();
  guidance.analysis_type = 'likelihood_weighted_imported_ensemble';
  guidance.model_family = get_char_field(ensemble_results,'model_family','icesurface');
  guidance.data_type = get_char_field(ensemble_results,'data_type','unknown');

  guidance.messages{end+1} = 'This is a likelihood-weighted imported ensemble result, not an MCMC chain.';
  guidance.messages{end+1} = 'Acceptance rate, burn-in and proposal tuning do not apply to this analysis.';

  if isfield(ensemble_results,'n_members')
      n_members = ensemble_results.n_members;
  elseif isfield(ensemble_results,'posterior_weight')
      n_members = numel(ensemble_results.posterior_weight);
  else
      n_members = NaN;
  end

  weights = [];
  if isfield(ensemble_results,'posterior_weight')
      weights = ensemble_results.posterior_weight(:);
  elseif isfield(ensemble_results,'member_table') && table_has_var(ensemble_results.member_table,'posterior_weight')
      weights = ensemble_results.member_table.posterior_weight(:);
  end

  finite_weights = weights(isfinite(weights));
  weight_sum = sum(finite_weights);

  guidance.n_members = n_members;
  guidance.n_finite_weights = numel(finite_weights);
  guidance.posterior_weight_sum = weight_sum;
  guidance.max_posterior_weight = NaN;
  guidance.effective_n_histories = NaN;

  if isempty(finite_weights)

      guidance.warnings{end+1} = 'No finite posterior weights were found.';
      guidance.suggestions{end+1} = 'Check whether all imported histories produced finite likelihoods.';

  elseif weight_sum <= 0 || ~isfinite(weight_sum)

      guidance.warnings{end+1} = 'Posterior weights were finite but did not have a positive finite sum.';
      guidance.suggestions{end+1} = 'Check log-likelihood values and underflow/overflow in weight normalisation.';

  else

      w_norm = finite_weights ./ weight_sum;
      guidance.max_posterior_weight = max(w_norm);
      guidance.effective_n_histories = 1 ./ sum(w_norm.^2);

      if abs(weight_sum - 1) > 1e-6
          guidance.warnings{end+1} = ['Posterior weights sum to ' num2str(weight_sum,'%.6g') ...
              ' rather than 1 over finite members.'];
      else
          guidance.messages{end+1} = 'Posterior weights sum to approximately 1 over finite members.';
      end

      if guidance.max_posterior_weight > 0.99
          guidance.warnings{end+1} = ['Posterior weight is concentrated in one history (maximum weight = ' ...
              num2str(guidance.max_posterior_weight,'%.3g') ').'];
          guidance.suggestions{end+1} = ['This is controlled by the likelihoods, data uncertainties, nuclide choices, start time and imported histories; ' ...
              'changing MCMC proposal settings will not spread these deterministic ensemble weights.'];
          guidance.suggestions{end+1} = 'Inspect the ranked log-likelihood / delta-log-likelihood panel to see whether non-leading histories are decisively worse or only hidden by linear-axis scaling.';
      elseif guidance.effective_n_histories < 2
          guidance.warnings{end+1} = ['The effective number of weighted histories is low (' ...
              num2str(guidance.effective_n_histories,'%.2f') ').'];
      else
          guidance.messages{end+1} = ['Effective number of weighted histories is ' ...
              num2str(guidance.effective_n_histories,'%.2f') '.'];
      end

  end

  % Best-ranked member information
  if isfield(ensemble_results,'ranked_table') && ~isempty(ensemble_results.ranked_table) && ...
          table_has_var(ensemble_results.ranked_table,'member_index')

      ranked = ensemble_results.ranked_table;
      guidance.best_member_index = ranked.member_index(1);

      if table_has_var(ranked,'member_short_name')
          guidance.best_member_short_name = ranked.member_short_name{1};
      else
          guidance.best_member_short_name = ['History_' num2str(guidance.best_member_index)];
      end

      if table_has_var(ranked,'posterior_weight')
          guidance.best_member_posterior_weight = ranked.posterior_weight(1);
      else
          guidance.best_member_posterior_weight = NaN;
      end

      if table_has_var(ranked,'logL_all')
          guidance.best_member_logL_all = ranked.logL_all(1);
          finite_logL = ranked.logL_all(isfinite(ranked.logL_all));

          if numel(finite_logL) > 1
              guidance.delta_logL_second_best = ranked.logL_all(2) - ranked.logL_all(1);
              if isfinite(guidance.delta_logL_second_best)
                  guidance.messages{end+1} = ['Second-ranked history has delta log-likelihood = ' ...
                      num2str(guidance.delta_logL_second_best,'%.3g') ' relative to the highest-ranked history.'];
              end
          else
              guidance.delta_logL_second_best = NaN;
          end
      end

  end

  if isfield(ensemble_results,'weighted_summary')
      guidance.messages{end+1} = 'Weighted derived summaries are available in ensemble_results.weighted_summary.';
  end

  if display_output

      fprintf('\nImported ensemble interpretation guidance\n')
      fprintf('-----------------------------------------\n')
      fprintf('Mode: %s / %s\n',guidance.model_family,guidance.data_type)

      if isfinite(n_members)
          fprintf('Imported histories: %d\n',n_members)
      end
      fprintf('Finite posterior weights: %d\n',guidance.n_finite_weights)
      if isfinite(guidance.posterior_weight_sum)
          fprintf('Posterior-weight sum: %.6g\n',guidance.posterior_weight_sum)
      end
      if isfinite(guidance.max_posterior_weight)
          fprintf('Maximum posterior weight: %.6g\n',guidance.max_posterior_weight)
      end
      if isfinite(guidance.effective_n_histories)
          fprintf('Effective number of weighted histories: %.3f\n',guidance.effective_n_histories)
      end
      if isfield(guidance,'best_member_index')
          fprintf('Highest-weight history: %s (member index %d)\n', ...
              guidance.best_member_short_name,guidance.best_member_index)
      end

      print_cell_block('Messages',guidance.messages);
      print_cell_block('Warnings',guidance.warnings);
      print_cell_block('Suggestions',guidance.suggestions);

      fprintf('\nInterpretation notes:\n')
      fprintf('  - This is deterministic likelihood weighting of fixed imported histories, not MCMC.\n')
      fprintf('  - Proposal widths, burn-in and acceptance rates do not apply.\n')
      fprintf('  - A single visible bar is expected when one history has a much higher likelihood than the rest.\n\n')

  end

end


function guidance = add_model_specific_mcmc_guidance(guidance,results,opts)

  model_family = lower(guidance.model_family);
  acc_mean = guidance.acceptance_rate_mean;
  acc_by_chain = guidance.acceptance_rate_by_chain;

  low_acceptance = (isfinite(acc_mean) && acc_mean < 0.15) || ...
      (~isempty(acc_by_chain) && any(acc_by_chain < 0.10));

  switch model_family

      case 'timeseries'

          if isfield(results,'summary') && isfield(results.summary,'derived_timeseries')
              guidance.messages{end+1} = 'TimeSeries derived posterior summaries are available in MCMC_results.summary.derived_timeseries.';

              derived_ts = results.summary.derived_timeseries;

              if isfield(derived_ts,'exposure_duration_nonzero_fraction') && ...
                      isfinite(derived_ts.exposure_duration_nonzero_fraction)

                  f_nonzero = derived_ts.exposure_duration_nonzero_fraction;

                  if f_nonzero == 0
                      guidance.warnings{end+1} = 'All retained TimeSeries posterior samples have zero exposure duration.';
                      guidance.suggestions{end+1} = ['This can be valid for an always-buried scenario, but if this is a synthetic/recovery test, ', ...
                          'choose threshold/start-time/data_use settings that generate non-zero exposure.'];
                  elseif f_nonzero < 0.05
                      guidance.messages{end+1} = ['Only ' num2str(100.*f_nonzero,'%.1f') ...
                          '% of retained TimeSeries posterior samples have non-zero exposure duration.'];
                  end

              end

              if isfield(derived_ts,'notes') && ~isempty(derived_ts.notes)
                  for nn = 1:numel(derived_ts.notes)
                      guidance.messages{end+1} = derived_ts.notes{nn};
                  end
              end
          end

          if strcmpi(guidance.data_type,'transect')
              guidance.messages{end+1} = 'TimeSeries transect MCMC uses one shared driver-derived exposure/burial history across transect samples unless sample_frac_buried is supplied.';
          elseif any(strcmpi(guidance.data_type,{'core_transect','core+transect'}))
              guidance.messages{end+1} = 'TimeSeries core+transect MCMC uses one shared threshold/start-time history and sums independent core and transect log-likelihoods.';
          end

          if low_acceptance
              guidance.suggestions{end+1} = ['For TimeSeries threshold/start-time MCMC, try mcmc_options.proposal_fraction = 0.02; ' ...
                  'alternatively set mcmc_options.proposal_widths.threshold_frac and proposal_widths.start_time_ka explicitly.'];
          end

      case 'icesurface'

          if isfield(results,'summary') && isfield(results.summary,'derived_icesurface')
              guidance.messages{end+1} = 'IceSurface derived posterior summaries are available in MCMC_results.summary.derived_icesurface.';
          end

          if strcmpi(guidance.data_type,'transect')
              guidance.messages{end+1} = 'IceSurface transect MCMC currently assumes a vertical/elevation transect, where cover is max(0, ice-surface elevation - sample elevation).';
          elseif any(strcmpi(guidance.data_type,{'core_transect','core+transect'}))
              guidance.messages{end+1} = 'IceSurface core+transect MCMC uses one shared ice-surface history and sums independent core and transect log-likelihoods.';
          end

          if low_acceptance
              guidance.suggestions{end+1} = ['For IceSurface MCMC, reduce proposal_fraction/proposal_scale, check stage-duration bounds, ' ...
                  'and inspect whether broad ice-surface histories produce sharp likelihood contrasts.'];
          end

      case 'onestage'

          if strcmpi(guidance.data_type,'transect')
              guidance.messages{end+1} = 'OneStage transect MCMC uses one shared constant-cover exposure/burial history across all transect samples.';
          elseif any(strcmpi(guidance.data_type,{'core_transect','core+transect'}))
              guidance.messages{end+1} = 'OneStage core+transect MCMC uses one shared constant-cover exposure/burial history and sums independent core and transect log-likelihoods.';
          end

          if low_acceptance
              guidance.suggestions{end+1} = ['For OneStage MCMC, reduce proposal_fraction/proposal_scale or narrow broad cover/start-time bounds ' ...
                  'using MC results where scientifically justified.'];
          end

      case {'periods','dynamicperiods','dynamic_periods'}

          if strcmpi(guidance.data_type,'core')
              guidance.messages{end+1} = 'DynamicPeriods core MCMC samples a shared model start time and shared period duration for the prescribed period mid-points.';
          elseif strcmpi(guidance.data_type,'transect')
              guidance.messages{end+1} = 'DynamicPeriods transect MCMC samples one shared period history across transect samples; optional burial_fraction is position-scaled as in the MC wrapper.';
          elseif any(strcmpi(guidance.data_type,{'core_transect','core+transect'}))
              guidance.messages{end+1} = 'DynamicPeriods core+transect MCMC uses one shared period history and sums independent core and transect log-likelihoods.';
          end

          if isfield(results,'summary') && isfield(results.summary,'derived_periods') && ...
                  isstruct(results.summary.derived_periods)
              guidance.messages{end+1} = 'DynamicPeriods derived posterior summaries are available in MCMC_results.summary.derived_periods.';

              derived_p = results.summary.derived_periods;

              if isfield(derived_p,'available') && ~derived_p.available
                  guidance.warnings{end+1} = 'DynamicPeriods derived posterior summaries were requested but could not be calculated.';
                  if isfield(derived_p,'error') && ~isempty(derived_p.error)
                      guidance.suggestions{end+1} = ['Check DynamicPeriods derived-summary error: ' derived_p.error];
                  end
              end

              if isfield(derived_p,'exposure_duration_nonzero_fraction') && ...
                      isfinite(derived_p.exposure_duration_nonzero_fraction)

                  f_nonzero = derived_p.exposure_duration_nonzero_fraction;

                  if f_nonzero == 0
                      guidance.warnings{end+1} = 'All retained DynamicPeriods posterior samples have zero exposure duration.';
                      guidance.suggestions{end+1} = ['This can be valid for an always-buried scenario, but if this is a synthetic/recovery test, ', ...
                          'choose start-time, period-duration and mids_type settings that generate non-zero exposure.'];
                  elseif f_nonzero < 0.05
                      guidance.messages{end+1} = ['Only ' num2str(100.*f_nonzero,'%.1f') ...
                          '% of retained DynamicPeriods posterior samples have non-zero exposure duration.'];
                  end

              end

              if isfield(derived_p,'notes') && ~isempty(derived_p.notes)
                  for nn = 1:numel(derived_p.notes)
                      guidance.messages{end+1} = derived_p.notes{nn};
                  end
              end
          elseif isfield(results,'summary') && isfield(results.summary,'derived_periods_error')
              guidance.warnings{end+1} = 'DynamicPeriods derived posterior summaries could not be calculated.';
              guidance.suggestions{end+1} = ['Check DynamicPeriods derived-summary error: ' results.summary.derived_periods_error];
          end

          if low_acceptance
              guidance.suggestions{end+1} = ['For DynamicPeriods MCMC, try mcmc_options.proposal_fraction = 0.02 or 0.03, ' ...
                  'or narrow start_time_bnds/expo_dur_bnds using the MC results where scientifically justified.'];
          end

      otherwise

          if low_acceptance && isfield(opts,'proposal_fraction')
              guidance.suggestions{end+1} = ['For this MCMC mode, try reducing proposal_fraction below ' ...
                  num2str(opts.proposal_fraction,'%.3g') ' and rerun a short diagnostic chain.'];
          end

  end

end


function guidance = initialise_guidance()

  guidance = struct();
  guidance.messages = {};
  guidance.warnings = {};
  guidance.suggestions = {};
  guidance.parameter_bound_notes = {};

end


function value = get_char_field(s,field_name,default_value)

  value = default_value;
  if isfield(s,field_name) && ~isempty(s.(field_name))
      value = s.(field_name);
      if isstring(value)
          value = char(value);
      elseif isnumeric(value)
          value = num2str(value);
      elseif iscell(value)
          value = value{1};
      end
  end

end


function tf = table_has_var(T,var_name)

  tf = false;
  if istable(T)
      tf = any(strcmp(T.Properties.VariableNames,var_name));
  end

end


function txt = integer_list(x)

  txt = sprintf('%d ',x(:));
  txt = strtrim(txt);

end



function txt = strjoin_local(items,delimiter)

  if nargin < 2 || isempty(delimiter)
      delimiter = ', ';
  end

  if isempty(items)
      txt = '';
      return
  end

  if ischar(items)
      txt = items;
      return
  end

  if isstring(items)
      items = cellstr(items);
  end

  if ~iscell(items)
      txt = '';
      return
  end

  txt = char(items{1});
  for ii = 2:numel(items)
      txt = [txt delimiter char(items{ii})];
  end

end


function print_cell_block(title_text,items)

  if isempty(items)
      return
  end

  fprintf('\n%s:\n',title_text)
  for ii = 1:numel(items)
      fprintf('  - %s\n',items{ii})
  end

end
