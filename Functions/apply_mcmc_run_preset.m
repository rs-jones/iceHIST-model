%
% mcmc_options = apply_mcmc_run_preset(mcmc_options,mcmc_run_preset)
%
% Applies a named run preset to an MCMC options structure.
%
% Supported presets are 'screening', 'inference' and 'custom'. The custom
% preset leaves the existing example-level options unchanged.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%
function mcmc_options = apply_mcmc_run_preset(mcmc_options,mcmc_run_preset)

    preset = lower(char(mcmc_run_preset));

    switch preset

        case 'screening'
            mcmc_options.n_chains = 2;
            mcmc_options.n_steps = 1000;
            mcmc_options.burnin = 250;
            mcmc_options.store_predictions = true;

        case 'inference'
            mcmc_options.n_chains = 4;
            mcmc_options.n_steps = 20000;
            mcmc_options.burnin = 5000;
            mcmc_options.store_predictions = true;

        case 'custom'
            % Example-level options unchanged

        otherwise
            error('Unknown mcmc_run_preset: %s',char(mcmc_run_preset))

    end

end
