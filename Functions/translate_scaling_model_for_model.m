%
% internal_scaling_model = translate_scaling_model_for_model(scaling_model)
%
% Converts user-facing scaling-model names to the CRONUScalc-style internal
% names expected by the model functions.
%
% For example, LSD is translated to SF and LSDn is translated to SA. Other
% names are passed through unchanged.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%
function internal_scaling_model = translate_scaling_model_for_model(scaling_model)

    if isstring(scaling_model)
        scaling_model = char(scaling_model);
    end

    switch lower(strtrim(scaling_model))
        case 'lsd'
            internal_scaling_model = 'SF';
        case 'lsdn'
            internal_scaling_model = 'SA';
        case 'lm'
            internal_scaling_model = 'LM';
        otherwise
            internal_scaling_model = char(scaling_model);
    end

end
