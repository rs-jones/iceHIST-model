%
% [model_family,data_type,inputsMC,mcmc_options,save_name] = configure_mcmc_example(mcmc_example)
%
% Builds the model-family label, data-type label, input-parameter structure,
% MCMC options and save-name for a named MCMC front-end example.
%
% The function centralises the presets used by Model_MCMC.m so the front-end
% script can remain a clean user-editable script without local helper
% functions.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%
function [model_family,data_type,inputsMC,mcmc_options,save_name] = configure_mcmc_example(mcmc_example)

    inputsMC = struct();
    inputsMC.nuclides = ["10Be","14C","26Al"];
    inputsMC.time_dependent_scaling = true;
    inputsMC.acceptance_mode = 'likelihood';
    inputsMC.combine_mode = 'all';
    inputsMC.initial_inventory_mode = 'zero';
    inputsMC.inheritance10_bnds = [];
    inputsMC.inheritance14_bnds = [];
    inputsMC.inheritance26_bnds = [];

    mcmc_options = base_mcmc_options();

    example = lower(char(mcmc_example));

    switch example

        case 'onestage_core_constant'
            model_family = 'onestage';
            data_type = 'core';
            save_name = 'MCMC_onestage_core_constant';
            inputsMC = configure_onestage_constant(inputsMC);

        case 'onestage_transect_constant'
            model_family = 'onestage';
            data_type = 'transect';
            save_name = 'MCMC_onestage_transect_constant';
            inputsMC = configure_onestage_constant(inputsMC);
            inputsMC.transect_type = 'vertical';

        case 'onestage_core_transect_constant'
            model_family = 'onestage';
            data_type = 'core_transect';
            save_name = 'MCMC_onestage_core_transect_constant';
            inputsMC = configure_onestage_constant(inputsMC);
            inputsMC.transect_type = 'vertical';

        case 'onestage_core_linear_thinning'
            model_family = 'onestage';
            data_type = 'core';
            save_name = 'MCMC_onestage_core_linear_thinning';
            inputsMC = configure_onestage_linear(inputsMC);

        case 'onestage_transect_linear_thinning'
            model_family = 'onestage';
            data_type = 'transect';
            save_name = 'MCMC_onestage_transect_linear_thinning';
            inputsMC = configure_onestage_linear(inputsMC);
            inputsMC.transect_type = 'vertical';

        case 'onestage_core_transect_linear_thinning'
            model_family = 'onestage';
            data_type = 'core_transect';
            save_name = 'MCMC_onestage_core_transect_linear_thinning';
            inputsMC = configure_onestage_linear(inputsMC);
            inputsMC.transect_type = 'vertical';

        case 'icesurface_core_linear_thinning'
            model_family = 'icesurface';
            data_type = 'core';
            save_name = 'MCMC_icesurface_core_linear_thinning';
            inputsMC = configure_icesurface_linear(inputsMC);

        case 'icesurface_transect_linear_thinning'
            model_family = 'icesurface';
            data_type = 'transect';
            save_name = 'MCMC_icesurface_transect_linear_thinning';
            inputsMC = configure_icesurface_linear(inputsMC);
            inputsMC.transect_type = 'vertical';

        case 'icesurface_core_transect_linear_thinning'
            model_family = 'icesurface';
            data_type = 'core_transect';
            save_name = 'MCMC_icesurface_core_transect_linear_thinning';
            inputsMC = configure_icesurface_linear(inputsMC);
            inputsMC.transect_type = 'vertical';

        case 'icesurface_core_multistage'
            model_family = 'icesurface';
            data_type = 'core';
            save_name = 'MCMC_icesurface_core_multistage';
            inputsMC = configure_icesurface_multistage(inputsMC);

        case 'icesurface_transect_multistage'
            model_family = 'icesurface';
            data_type = 'transect';
            save_name = 'MCMC_icesurface_transect_multistage';
            inputsMC = configure_icesurface_multistage(inputsMC);
            inputsMC.transect_type = 'vertical';

        case 'icesurface_core_transect_multistage'
            model_family = 'icesurface';
            data_type = 'core_transect';
            save_name = 'MCMC_icesurface_core_transect_multistage';
            inputsMC = configure_icesurface_multistage(inputsMC);
            inputsMC.transect_type = 'vertical';

        case 'icesurface_core_cyclic'
            model_family = 'icesurface';
            data_type = 'core';
            save_name = 'MCMC_icesurface_core_cyclic';
            inputsMC = configure_icesurface_cyclic(inputsMC);

        case 'icesurface_transect_cyclic'
            model_family = 'icesurface';
            data_type = 'transect';
            save_name = 'MCMC_icesurface_transect_cyclic';
            inputsMC = configure_icesurface_cyclic(inputsMC);
            inputsMC.transect_type = 'vertical';

        case 'icesurface_core_transect_cyclic'
            model_family = 'icesurface';
            data_type = 'core_transect';
            save_name = 'MCMC_icesurface_core_transect_cyclic';
            inputsMC = configure_icesurface_cyclic(inputsMC);
            inputsMC.transect_type = 'vertical';

        case 'timeseries_core_threshold'
            model_family = 'timeseries';
            data_type = 'core';
            save_name = 'MCMC_timeseries_core_threshold';
            inputsMC = configure_timeseries_threshold(inputsMC);
            mcmc_options.proposal_fraction = 0.03;

        case 'timeseries_transect_threshold'
            model_family = 'timeseries';
            data_type = 'transect';
            save_name = 'MCMC_timeseries_transect_threshold';
            inputsMC = configure_timeseries_threshold(inputsMC);
            inputsMC.transect_type = 'vertical';
            inputsMC.consistency_rule = 'all';
            mcmc_options.proposal_fraction = 0.03;

        case 'timeseries_core_transect_threshold'
            model_family = 'timeseries';
            data_type = 'core_transect';
            save_name = 'MCMC_timeseries_core_transect_threshold';
            inputsMC = configure_timeseries_threshold(inputsMC);
            inputsMC.transect_type = 'vertical';
            inputsMC.consistency_rule = 'all';
            mcmc_options.proposal_fraction = 0.03;

        case 'periods_core_dynamic'
            model_family = 'periods';
            data_type = 'core';
            save_name = 'MCMC_periods_core_dynamic';
            inputsMC = configure_periods_dynamic(inputsMC);
            mcmc_options.proposal_fraction = 0.03;

        case 'periods_transect_dynamic'
            model_family = 'periods';
            data_type = 'transect';
            save_name = 'MCMC_periods_transect_dynamic';
            inputsMC = configure_periods_dynamic(inputsMC);
            inputsMC.transect_type = 'vertical';
            inputsMC.consistency_rule = 'all';
            inputsMC.ice_cover_depth_m = 250;
            inputsMC.burialfrac_bnds = [];
            mcmc_options.proposal_fraction = 0.03;

        case 'periods_core_transect_dynamic'
            model_family = 'periods';
            data_type = 'core_transect';
            save_name = 'MCMC_periods_core_transect_dynamic';
            inputsMC = configure_periods_dynamic(inputsMC);
            inputsMC.transect_type = 'vertical';
            inputsMC.consistency_rule = 'all';
            inputsMC.ice_cover_depth_m = 250;
            inputsMC.burialfrac_bnds = [];
            mcmc_options.proposal_fraction = 0.03;

        otherwise
            error('Unknown mcmc_example: %s',char(mcmc_example))

    end

end
