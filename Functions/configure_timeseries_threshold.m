%
% inputsMC = configure_timeseries_threshold(inputsMC)
%
% Adds the default TimeSeries threshold-model MCMC parameter bounds and
% assumptions to an existing inputsMC structure.
%
% The selected driver file is loaded later by Model_MCMC.m so this helper
% remains a lightweight preset-definition function.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%
function inputsMC = configure_timeseries_threshold(inputsMC)

    inputsMC.driver_name = 'PD09_ice_vol.mat';
    inputsMC.threshold_frac_bnds = [0 1];
    inputsMC.start_time_bnds = [20 130];
    inputsMC.data_use = 'opposite';
    inputsMC.frac_buried_bnds = [];
    inputsMC.ice_cover_depth_m = 250;

    inputsMC.snow_depth_bnds = [];
    inputsMC.subaerial_erosion_bnds = [];
    inputsMC.subglacial_erosion_bnds = [];

end
