%
% assert_mcmc_frontend_dependencies()
%
% Checks that the main functions required by Model_MCMC.m are available on
% the Matlab path.
%
% This helper is intended to catch path/setup problems before the model has
% begun loading data or sampling.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%
function assert_mcmc_frontend_dependencies()

    required_functions = {'run_mcmc','get_data_101426','get_pars','interpret_mcmc_results'};

    for ii = 1:numel(required_functions)
        if exist(required_functions{ii},'file') ~= 2
            error(['Required function not found on the Matlab path: ' required_functions{ii} '.m. ', ...
                'Run Model_MCMC.m from the full model-suite root folder, not from a patch-only folder.'])
        end
    end

end
