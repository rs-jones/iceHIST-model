%
% MCMC_results = run_mcmc_periods_core_transect(model_data,model_inputs,model_interval,mcmc_options)
%
% DynamicPeriods combined core+transect MCMC sampler. One shared
% DynamicPeriods exposure/burial history is evaluated against both datasets
% at every MCMC step.
%
% Scope of this implementation:
%   - DynamicPeriods / Periods model
%   - combined core + transect data
%   - prescribed period mid-points with one shared period duration
%   - optional initial exposure, snow, erosion, inheritance and transect
%     burial-fraction parameters
%   - Metropolis-Hastings random-walk sampler with optional burn-in proposal
%     adaptation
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

function MCMC_results = run_mcmc_periods_core_transect(model_data,model_inputs,model_interval,mcmc_options)

  if nargin < 3 || isempty(model_interval)
      model_interval = 1000;
  end

  if nargin < 4 || isempty(mcmc_options)
      mcmc_options = struct();
  end

  if ~isstruct(model_data) || ~isfield(model_data,'core') || ~isfield(model_data,'transect')
      error('model_data must be a struct with fields .core and .transect.');
  end

  this_function_dir = fileparts(mfilename('fullpath'));
  if ~isempty(this_function_dir) && exist(this_function_dir,'dir')
      addpath(this_function_dir);
      rehash;
  end

  if exist('build_mcmc_parameter_schema','file') ~= 2
      error(['Required helper build_mcmc_parameter_schema.m was not found on the Matlab path. ', ...
             'Confirm that Functions/build_mcmc_parameter_schema.m was copied from the latest patch ', ...
             'and run addpath(genpath(pwd)) from the model-suite root.']);
  end

  mcmc_options = set_default_mcmc_options(mcmc_options);

  % MCMC needs a likelihood. The scenario evaluator still calculates all
  % formal fit fields, but likelihood should be available for the posterior.
  model_inputs.acceptance_mode = 'likelihood';
  if ~isfield(model_inputs,'combine_mode') || isempty(model_inputs.combine_mode)
      model_inputs.combine_mode = 'all';
  end

  if ~isfield(model_inputs,'expo_mids') || isempty(model_inputs.expo_mids)
      error('run_mcmc_periods_core_transect requires model_inputs.expo_mids.');
  end
  if ~isfield(model_inputs,'mids_type') || isempty(model_inputs.mids_type)
      model_inputs.mids_type = 'exposure';
  end

  if ~isfield(model_inputs,'nuclides') || isempty(model_inputs.nuclides)
      model_inputs.nuclides = ["10Be","14C","26Al"];
  end

  if ~isfield(model_inputs,'transect_type') || isempty(model_inputs.transect_type)
      model_inputs.transect_type = 'vertical';
  end
  if ~isfield(model_inputs,'consistency_rule') || isempty(model_inputs.consistency_rule)
      model_inputs.consistency_rule = 'all';
  end

  % Prepare data once. Each MCMC step reuses the same prepared sample
  % structures and only changes scenario parameters.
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

  prepared_model_data.core = core_data;
  prepared_model_data.transect = transect_data;

  if ~isfield(model_inputs,'rock_density') || isempty(model_inputs.rock_density)
      model_inputs.rock_density = infer_rock_density_from_data([core_data(:); transect_data(:)]);
  end
  model_inputs.core_density = get_field_default(model_inputs,'core_density',model_inputs.rock_density);
  model_inputs.transect_density = get_field_default(model_inputs,'transect_density',model_inputs.rock_density);

  schema = build_mcmc_parameter_schema('periods','core_transect',model_inputs);
  schema = apply_mcmc_proposal_options(schema,mcmc_options);

  param_names = {schema.name};
  n_params = numel(schema);
  n_core = numel(core_data);
  n_transect = numel(transect_data);

  n_steps = mcmc_options.n_steps;
  n_chains = mcmc_options.n_chains;

  params_array = NaN(n_steps,n_params,n_chains);
  logL = NaN(n_steps,n_chains);
  logPrior = NaN(n_steps,n_chains);
  logPosterior = NaN(n_steps,n_chains);
  move_accepted = false(n_steps,n_chains);
  proposal_scale_used = NaN(n_steps,n_chains);
  proposal_scale_adapted = false(n_steps,n_chains);
  proposal_acceptance_window = NaN(n_steps,n_chains);
  proposal_scale_final_by_chain = NaN(1,n_chains);

  if mcmc_options.store_predictions
      pred_core_10 = NaN(n_steps,n_core,n_chains);
      pred_core_14 = NaN(n_steps,n_core,n_chains);
      pred_core_26 = NaN(n_steps,n_core,n_chains);
      pred_transect_10 = NaN(n_steps,n_transect,n_chains);
      pred_transect_14 = NaN(n_steps,n_transect,n_chains);
      pred_transect_26 = NaN(n_steps,n_transect,n_chains);
  else
      pred_core_10 = [];
      pred_core_14 = [];
      pred_core_26 = [];
      pred_transect_10 = [];
      pred_transect_14 = [];
      pred_transect_26 = [];
  end

  best_logpost = -Inf;
  best_result = [];
  best_params = [];

  constraints.enforce_duration_constraint = mcmc_options.enforce_duration_constraint;

  for cc = 1:n_chains

      current_proposal_scale = mcmc_options.proposal_scale;

      [current_params,current_result,current_logPrior,current_logL,current_logPost] = ...
          initialise_chain(prepared_model_data,model_inputs,schema,constraints,model_interval,mcmc_options.max_initialisation_attempts);

      for ss = 1:n_steps

          proposal_scale_used(ss,cc) = current_proposal_scale;

          if ss == 1
              accepted_this_step = true;
          else

              proposed_params = propose_mcmc_params(current_params,schema,current_proposal_scale);
              proposed_logPrior = log_prior_mcmc(proposed_params,schema,constraints);

              if isfinite(proposed_logPrior)

                  try
                      proposed_result = evaluate_scenario_periods_core_transect(prepared_model_data,model_inputs,proposed_params,model_interval);
                      proposed_logL = proposed_result.logL_all;
                  catch ME
                      if mcmc_options.stop_on_error
                          rethrow(ME)
                      else
                          proposed_logL = -Inf;
                          proposed_result = [];
                      end
                  end

                  proposed_logPost = proposed_logPrior + proposed_logL;

              else

                  proposed_logL = -Inf;
                  proposed_logPost = -Inf;
                  proposed_result = [];

              end

              log_alpha = proposed_logPost - current_logPost;

              if isfinite(log_alpha) && log(rand) < min(0,log_alpha)
                  current_params = proposed_params;
                  current_result = proposed_result;
                  current_logPrior = proposed_logPrior;
                  current_logL = proposed_logL;
                  current_logPost = proposed_logPost;
                  accepted_this_step = true;
              else
                  accepted_this_step = false;
              end

          end

          params_array(ss,:,cc) = params_to_row(current_params,param_names);
          logPrior(ss,cc) = current_logPrior;
          logL(ss,cc) = current_logL;
          logPosterior(ss,cc) = current_logPost;
          move_accepted(ss,cc) = accepted_this_step;

          if mcmc_options.store_predictions && ~isempty(current_result)
              pred_core_10(ss,:,cc) = current_result.bestfits_core.predN_10(1,:);
              pred_core_14(ss,:,cc) = current_result.bestfits_core.predN_14(1,:);
              pred_core_26(ss,:,cc) = current_result.bestfits_core.predN_26(1,:);
              pred_transect_10(ss,:,cc) = current_result.bestfits_transect.predN_10(1,:);
              pred_transect_14(ss,:,cc) = current_result.bestfits_transect.predN_14(1,:);
              pred_transect_26(ss,:,cc) = current_result.bestfits_transect.predN_26(1,:);
          end

          if current_logPost > best_logpost
              best_logpost = current_logPost;
              best_result = current_result;
              best_params = current_params;
          end

          [current_proposal_scale,proposal_scale_adapted(ss,cc),proposal_acceptance_window(ss,cc)] = ...
              update_mcmc_proposal_scale(current_proposal_scale,move_accepted(:,cc),ss,mcmc_options);

      end

      proposal_scale_final_by_chain(cc) = current_proposal_scale;

  end

  MCMC_results = struct();
  MCMC_results.model_family = 'periods';
  MCMC_results.data_type = 'core_transect';
  MCMC_results.sampling_method = 'mcmc';
  MCMC_results.model_inputs = model_inputs;
  MCMC_results.model_interval = model_interval;
  MCMC_results.core_data = core_data;
  MCMC_results.transect_data = transect_data;
  MCMC_results.param_schema = schema;
  MCMC_results.param_names = param_names;
  MCMC_results.mcmc_options = mcmc_options;

  MCMC_results.chain.params = params_array;
  MCMC_results.chain.logL = logL;
  MCMC_results.chain.logPrior = logPrior;
  MCMC_results.chain.logPosterior = logPosterior;
  MCMC_results.chain.move_accepted = move_accepted;
  MCMC_results.chain.proposal_scale_used = proposal_scale_used;
  MCMC_results.chain.proposal_scale_adapted = proposal_scale_adapted;
  MCMC_results.chain.proposal_acceptance_window = proposal_acceptance_window;
  MCMC_results.chain.proposal_scale_final_by_chain = proposal_scale_final_by_chain;
  MCMC_results.chain.pred_core_10 = pred_core_10;
  MCMC_results.chain.pred_core_14 = pred_core_14;
  MCMC_results.chain.pred_core_26 = pred_core_26;
  MCMC_results.chain.pred_transect_10 = pred_transect_10;
  MCMC_results.chain.pred_transect_14 = pred_transect_14;
  MCMC_results.chain.pred_transect_26 = pred_transect_26;

  MCMC_results.best.params = best_params;
  MCMC_results.best.logPosterior = best_logpost;
  MCMC_results.best.result = best_result;

  MCMC_results.summary = summarise_mcmc_results(MCMC_results);

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%% Local helpers %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function opts = set_default_mcmc_options(opts)

  if ~isfield(opts,'n_chains') || isempty(opts.n_chains)
      opts.n_chains = 2;
  end
  if ~isfield(opts,'n_steps') || isempty(opts.n_steps)
      opts.n_steps = 1000;
  end
  if ~isfield(opts,'burnin') || isempty(opts.burnin)
      opts.burnin = max(0,round(0.2 .* opts.n_steps));
  end
  if ~isfield(opts,'proposal_scale') || isempty(opts.proposal_scale)
      opts.proposal_scale = 1;
  end
  if ~isfield(opts,'proposal_fraction') || isempty(opts.proposal_fraction)
      opts.proposal_fraction = 0.03;
  end
  if ~isfield(opts,'proposal_widths')
      opts.proposal_widths = struct();
  end
  if ~isfield(opts,'adapt_proposal') || isempty(opts.adapt_proposal)
      opts.adapt_proposal = true;
  end
  if ~isfield(opts,'target_acceptance') || isempty(opts.target_acceptance)
      opts.target_acceptance = [0.2 0.5];
  end
  if ~isfield(opts,'adapt_interval') || isempty(opts.adapt_interval)
      opts.adapt_interval = 50;
  end
  if ~isfield(opts,'adapt_scale_factor') || isempty(opts.adapt_scale_factor)
      opts.adapt_scale_factor = 1.5;
  end
  if ~isfield(opts,'adapt_during_burnin_only') || isempty(opts.adapt_during_burnin_only)
      opts.adapt_during_burnin_only = true;
  end
  if ~isfield(opts,'min_proposal_scale') || isempty(opts.min_proposal_scale)
      opts.min_proposal_scale = 1e-3;
  end
  if ~isfield(opts,'max_proposal_scale') || isempty(opts.max_proposal_scale)
      opts.max_proposal_scale = 100;
  end
  if ~isfield(opts,'store_predictions') || isempty(opts.store_predictions)
      opts.store_predictions = false;
  end
  if ~isfield(opts,'stop_on_error') || isempty(opts.stop_on_error)
      opts.stop_on_error = false;
  end
  if ~isfield(opts,'max_initialisation_attempts') || isempty(opts.max_initialisation_attempts)
      opts.max_initialisation_attempts = 200;
  end
  if ~isfield(opts,'enforce_duration_constraint') || isempty(opts.enforce_duration_constraint)
      opts.enforce_duration_constraint = true;
  end

end


function schema = apply_mcmc_proposal_options(schema,opts)

  for ii = 1:numel(schema)

      range = schema(ii).bounds(2)-schema(ii).bounds(1);

      if range > 0
          schema(ii).proposal_width = opts.proposal_fraction .* range;
      else
          schema(ii).proposal_width = 0;
      end

      if isfield(opts.proposal_widths,schema(ii).name) && ~isempty(opts.proposal_widths.(schema(ii).name))
          schema(ii).proposal_width = opts.proposal_widths.(schema(ii).name);
      end

  end

end


function [params,result,lp,ll,lpost] = initialise_chain(model_data,model_inputs,schema,constraints,model_interval,max_attempts)

  for attempt = 1:max_attempts

      params = draw_params_from_prior(schema);
      lp = log_prior_mcmc(params,schema,constraints);

      if ~isfinite(lp)
          continue
      end

      try
          result = evaluate_scenario_periods_core_transect(model_data,model_inputs,params,model_interval);
          ll = result.logL_all;
      catch
          ll = -Inf;
          result = [];
      end

      lpost = lp + ll;

      if isfinite(lpost)
          return
      end

  end

  error('Could not initialise a DynamicPeriods core+transect MCMC chain with finite posterior after %d attempts.',max_attempts);

end


function row = params_to_row(params,param_names)

  row = NaN(1,numel(param_names));

  for ii = 1:numel(param_names)
      if isfield(params,param_names{ii})
          row(ii) = params.(param_names{ii});
      end
  end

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


function value = get_field_default(s,field_name,default_value)

  value = default_value;
  if isstruct(s) && isfield(s,field_name) && ~isempty(s.(field_name))
      value = s.(field_name);
  end

end
