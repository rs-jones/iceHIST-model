%
% inputsMC = configure_periods_dynamic(inputsMC)
%
% Adds the default DynamicPeriods MCMC parameter bounds and period mid-points
% to an existing inputsMC structure.
%
% This helper stores the preset configuration only; dynamic-period scenario
% generation and fit evaluation are handled elsewhere in the model suite.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%
function inputsMC = configure_periods_dynamic(inputsMC)

    inputsMC.expo_mids = [4,8,15,22,25,28,33,35,44,53,67,86,92,104,165];
    inputsMC.mids_type = 'exposure';
    inputsMC.start_time_bnds = [20 130];
    inputsMC.expo_dur_bnds = [1 15];
    inputsMC.startexpo_bnds = [];
    inputsMC.recent_expo_sample = [];

    inputsMC.snow_depth_bnds = [];
    inputsMC.subaerial_erosion_bnds = [];
    inputsMC.subglacial_erosion_bnds = [];

end
