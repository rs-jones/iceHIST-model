%
% print_mcmc_setup_summary(mcmc_example,model_family,data_type,mcmc_run_preset,save_name,mcmc_options,scaling_model,internal_scaling_model)
%
% Prints a compact command-window summary of the selected MCMC front-end
% setup before sampling begins.
%
% This is a reporting helper only; it does not modify model inputs or MCMC
% options.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%
function print_mcmc_setup_summary(mcmc_example,model_family,data_type,mcmc_run_preset,save_name,mcmc_options,scaling_model,internal_scaling_model)

    fprintf('\nMCMC run setup\n')
    fprintf('--------------\n')
    fprintf('Example: %s\n',char(mcmc_example))
    fprintf('Mode: %s / %s\n',char(model_family),char(data_type))
    fprintf('Preset: %s\n',char(mcmc_run_preset))
    fprintf('Save name: %s\n',char(save_name))
    fprintf('Scaling: %s  (internal CRONUScalc name: %s)\n',char(scaling_model),char(internal_scaling_model))
    fprintf('Chains: %d; steps: %d; burn-in: %d\n',mcmc_options.n_chains,mcmc_options.n_steps,mcmc_options.burnin)
    if isfield(mcmc_options,'proposal_fraction')
        fprintf('Proposal fraction: %.4g\n',mcmc_options.proposal_fraction)
    end
    fprintf('\n')

end
