%
% inputsMC = configure_icesurface_cyclic(inputsMC)
%
% Adds the default IceSurface cyclic-curve MCMC parameter bounds and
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
function inputsMC = configure_icesurface_cyclic(inputsMC)

    inputsMC = configure_icesurface_common(inputsMC);

    inputsMC.ice_history_mode = 'cyclic_curve';
    inputsMC.curve_type = 'raised_cosine';
    inputsMC.baseline_bnds = [0 200];
    inputsMC.amplitude_bnds = [50 500];
    inputsMC.period_bnds = [20 100];
    inputsMC.phase_bnds = [0 1];

end
