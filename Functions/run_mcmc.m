%
% MCMC_results = run_mcmc(model_family,data_type,model_data,model_inputs,model_interval,mcmc_options)
%
% Generic MCMC dispatcher for the iceHIST cosmogenic nuclide model suite.
%
% Supported random-walk MCMC targets:
%   model_family = 'onestage',   data_type = 'core', 'transect' or 'core_transect', cover_mode = 'constant' or 'linear_thinning'
%   model_family = 'icesurface', data_type = 'core', 'transect' or 'core_transect', ice_history_mode = 'linear_thinning', 'multistage_piecewise' or 'cyclic_curve'
%   model_family = 'timeseries', data_type = 'core', 'transect' or 'core_transect'
%   model_family = 'periods',    data_type = 'core', 'transect' or 'core_transect'
%
% Imported IceSurface ensembles are evaluated separately with
% Model_icesurface_imported_ensemble_weights.m.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function MCMC_results = run_mcmc(model_family,data_type,model_data,model_inputs,model_interval,mcmc_options)

  if nargin < 6
      mcmc_options = struct();
  end

  if nargin < 5 || isempty(model_interval)
      model_interval = 1000;
  end

  model_family = lower(char(model_family));
  data_type = lower(char(data_type));

  switch model_family

      case 'onestage'

          switch strrep(data_type,'+','_')

              case 'core'

                  MCMC_results = run_mcmc_onestage_core(model_data,model_inputs,model_interval,mcmc_options);

              case 'transect'

                  MCMC_results = run_mcmc_onestage_transect(model_data,model_inputs,model_interval,mcmc_options);

              case 'core_transect'

                  MCMC_results = run_mcmc_onestage_core_transect(model_data,model_inputs,model_interval,mcmc_options);

              otherwise

                  error(['MCMC for OneStage data_type = ' data_type ' is not supported by this MCMC dispatcher. ' ...
                         'The supported MCMC modes are OneStage core, transect and core_transect constant-cover modes.']);

          end

      case 'icesurface'

          switch strrep(data_type,'+','_')

              case 'core'

                  MCMC_results = run_mcmc_icesurface_core(model_data,model_inputs,model_interval,mcmc_options);

              case 'transect'

                  MCMC_results = run_mcmc_icesurface_transect(model_data,model_inputs,model_interval,mcmc_options);

              case 'core_transect'

                  MCMC_results = run_mcmc_icesurface_core_transect(model_data,model_inputs,model_interval,mcmc_options);

              otherwise

                  error(['MCMC for IceSurface data_type = ' data_type ' is not supported by this MCMC dispatcher. ' ...
                         'The supported MCMC modes are IceSurface core, transect and core_transect multistage_piecewise modes.']);

          end

      case 'timeseries'

          switch strrep(data_type,'+','_')

              case 'core'

                  MCMC_results = run_mcmc_timeseries_core(model_data,model_inputs,model_interval,mcmc_options);

              case 'transect'

                  MCMC_results = run_mcmc_timeseries_transect(model_data,model_inputs,model_interval,mcmc_options);

              case 'core_transect'

                  MCMC_results = run_mcmc_timeseries_core_transect(model_data,model_inputs,model_interval,mcmc_options);

              otherwise

                  error(['MCMC for TimeSeries data_type = ' data_type ' is not supported by this MCMC dispatcher. ' ...
                         'The supported MCMC modes are TimeSeries core, transect and core_transect threshold/start-time modes.']);

          end

      case {'periods','dynamicperiods','dynamic_periods'}

          switch strrep(data_type,'+','_')

              case 'core'

                  MCMC_results = run_mcmc_periods_core(model_data,model_inputs,model_interval,mcmc_options);

              case 'transect'

                  MCMC_results = run_mcmc_periods_transect(model_data,model_inputs,model_interval,mcmc_options);

              case 'core_transect'

                  MCMC_results = run_mcmc_periods_core_transect(model_data,model_inputs,model_interval,mcmc_options);

              otherwise

                  error(['MCMC for DynamicPeriods data_type = ' data_type ' is not supported by this MCMC dispatcher. ' ...
                         'The supported MCMC modes are DynamicPeriods core, transect and core_transect.']);

          end

      otherwise

          error(['MCMC for model_family = ' model_family ' is not supported by this MCMC dispatcher. ' ...
                 'Use one of the supported MCMC examples in Model_MCMC.m or the standard MC front-end for unsupported sub-modes.']);

  end

end
