%
% mcmc_options = base_mcmc_options()
%
% Returns the default random-walk MCMC options used by Model_MCMC.m before
% applying a run preset or user-specified overrides.
%
% The returned structure controls chain length, burn-in, proposal scaling,
% adaptation and prediction storage.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%
function mcmc_options = base_mcmc_options()

    mcmc_options = struct();

    mcmc_options.n_chains = 2;
    mcmc_options.n_steps = 1000;
    mcmc_options.burnin = 250;
    mcmc_options.store_predictions = true;

    mcmc_options.proposal_fraction = 0.05;
    mcmc_options.adapt_proposal = true;
    mcmc_options.target_acceptance = [0.2 0.5];
    mcmc_options.adapt_interval = 50;
    mcmc_options.adapt_during_burnin_only = true;
    mcmc_options.adapt_scale_factor = 1.5;

    mcmc_options.enforce_duration_constraint = true;

end
