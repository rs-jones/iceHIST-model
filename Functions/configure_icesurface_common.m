%
% inputsMC = configure_icesurface_common(inputsMC)
%
% Adds input fields shared by the IceSurface MCMC presets.
%
% Scenario-specific IceSurface helpers call this function first, then add
% linear-thinning, multistage or cyclic history settings.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%
function inputsMC = configure_icesurface_common(inputsMC)

    inputsMC.start_time_bnds = [20 130];
    inputsMC.present_ice_surface_m = 0;
    inputsMC.site_elevation_m = [];
    inputsMC.sample_positions_m = [];
    inputsMC.sample_height_m = [];
    inputsMC.consistency_rule = 'all';
    inputsMC.min_ice_surface_m = 0;
    inputsMC.max_ice_surface_m = Inf;
    inputsMC.duration_policy = 'truncate_oldest';

    inputsMC.snow_depth_bnds = [];
    inputsMC.subaerial_erosion_bnds = [];
    inputsMC.subglacial_erosion_bnds = [];

end
