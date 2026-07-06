%
% options = apply_option_overrides(options,overrides)
%
% Applies user-specified option overrides to an existing options structure.
%
% Each field in overrides replaces or adds the corresponding field in
% options. An empty override structure leaves options unchanged.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%
function options = apply_option_overrides(options,overrides)

    if nargin < 2 || isempty(overrides)
        return
    end

    if ~isstruct(overrides)
        error('custom_mcmc_options must be a structure.')
    end

    fields = fieldnames(overrides);
    for ii = 1:numel(fields)
        options.(fields{ii}) = overrides.(fields{ii});
    end

end
