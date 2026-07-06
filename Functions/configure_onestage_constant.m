%
% inputsMC = configure_onestage_constant(inputsMC)
%
% Adds the default OneStage constant-cover MCMC parameter bounds and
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
function inputsMC = configure_onestage_constant(inputsMC)

    inputsMC.cover_mode = 'constant';
    inputsMC.final_state = 'exposed';
    inputsMC.start_time_bnds = [20 100];
    inputsMC.final_duration_bnds = [1 20];
    inputsMC.cover_depth_bnds = [250 250];
    inputsMC.cover_type = 'ice';

    inputsMC.snow_depth_bnds = [];
    inputsMC.subaerial_erosion_bnds = [];
    inputsMC.subglacial_erosion_bnds = [];

end
