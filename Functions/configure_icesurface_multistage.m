%
% inputsMC = configure_icesurface_multistage(inputsMC)
%
% Adds the default IceSurface multistage-piecewise MCMC parameter bounds and
% assumptions to an existing inputsMC structure.
%
% This helper defines the stage sequence used by the matching Model_MCMC.m
% examples, but does not perform sampling or likelihood evaluation.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%
function inputsMC = configure_icesurface_multistage(inputsMC)

    inputsMC = configure_icesurface_common(inputsMC);

    inputsMC.ice_history_mode = 'multistage_piecewise';

    inputsMC.stages = struct([]);

    inputsMC.stages(1).type = 'thinning';
    inputsMC.stages(1).duration_bnds = [1 6];
    inputsMC.stages(1).rate_bnds = [5 40];

    inputsMC.stages(2).type = 'thickening';
    inputsMC.stages(2).duration_bnds = [1 8];
    inputsMC.stages(2).rate_bnds = [5 40];

    inputsMC.stages(3).type = 'constant';
    inputsMC.stages(3).duration_bnds = [10 100];

end
