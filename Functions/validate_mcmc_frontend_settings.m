%
% validate_mcmc_frontend_settings(model_interval,mcmc_options)
%
% Performs basic validation checks for user-facing MCMC settings.
%
% This function checks model interval, chain number, step number and burn-in
% before the MCMC sampler is called.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%
function validate_mcmc_frontend_settings(model_interval,mcmc_options)

    if ~ismember(model_interval,[10 100 1000])
        warning('model_interval is usually 10, 100 or 1000 years. Check that this value is intentional.')
    end

    if ~isfield(mcmc_options,'n_chains') || mcmc_options.n_chains < 1
        error('mcmc_options.n_chains must be at least 1.')
    end

    if ~isfield(mcmc_options,'n_steps') || mcmc_options.n_steps < 2
        error('mcmc_options.n_steps must be at least 2.')
    end

    if ~isfield(mcmc_options,'burnin') || mcmc_options.burnin < 0
        error('mcmc_options.burnin must be zero or positive.')
    end

    if mcmc_options.burnin >= mcmc_options.n_steps
        error('mcmc_options.burnin must be smaller than mcmc_options.n_steps.')
    end

end
