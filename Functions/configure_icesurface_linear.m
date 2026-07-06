%
% inputsMC = configure_icesurface_linear(inputsMC)
%
% Adds the default IceSurface linear-thinning MCMC parameter bounds and
% assumptions to an existing inputsMC structure.
%
% This helper is used by configure_mcmc_example.m and contains preset values
% only; it does not run the forward model or evaluate model fit.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%
function inputsMC = configure_icesurface_linear(inputsMC)

    inputsMC = configure_icesurface_common(inputsMC);

    inputsMC.ice_history_mode = 'linear_thinning';
    inputsMC.thinning_rate_bnds = [1 20];
    inputsMC.thinning_end_bnds = [0 20];
    inputsMC.initial_ice_surface_m = 250;
    inputsMC.final_ice_surface_m = 0;

end
