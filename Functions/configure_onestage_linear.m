%
% inputsMC = configure_onestage_linear(inputsMC)
%
% Adds the default OneStage linear-thinning MCMC parameter bounds and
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
function inputsMC = configure_onestage_linear(inputsMC)

    inputsMC.cover_mode = 'linear_thinning';
    inputsMC.final_state = 'exposed';
    inputsMC.cover_type = 'ice';
    inputsMC.start_time_bnds = [20 100];
    inputsMC.thinning_rate_bnds = [1 20];
    inputsMC.thinning_end_bnds = [0 20];

    inputsMC.initial_ice_surface_m = 250;
    inputsMC.site_elevation_m = 0;
    inputsMC.final_ice_surface_m = 0;

    inputsMC.consistency_rule = 'all';
    inputsMC.snow_depth_bnds = [];
    inputsMC.subaerial_erosion_bnds = [];
    inputsMC.subglacial_erosion_bnds = [];

end
