%
% idx = select_mc_bestfit_index(MC_results,selection_field)
%
% Selects the minimum finite formal chi-square MC scenario for the nuclide
% group and dataset indicated by a concentration-plot selection field.
% Returns [] rather than selecting an arbitrary scenario if no valid score
% is available. The returned index refers to the original MC scenario.
%
% Part of the iceHIST model suite.
%
%
%%
function idx = select_mc_bestfit_index(MC_results,selection_field)

    idx = [];

    if contains(selection_field,'bestfits_combined')
        data_field = 'bestfits_combined';
    elseif contains(selection_field,'bestfits_transect')
        data_field = 'bestfits_transect';
    else
        data_field = 'bestfits_core';
    end

    if ~isfield(MC_results,data_field)
        warning('Best-fit selection: %s is missing.',data_field);
        return
    end

    bf = MC_results.(data_field);

    if contains(selection_field,'1014')
        suffix = '1014';
    elseif contains(selection_field,'1026')
        suffix = '1026';
    elseif contains(selection_field,'N10') || ~isempty(regexp(selection_field,'_(10)(\D|$)','once'))
        suffix = '10';
    elseif contains(selection_field,'N14') || ~isempty(regexp(selection_field,'_(14)(\D|$)','once'))
        suffix = '14';
    elseif contains(selection_field,'N26') || ~isempty(regexp(selection_field,'_(26)(\D|$)','once'))
        suffix = '26';
    else
        suffix = 'all';
    end

    score_field = ['chi2_' suffix];

    if ~isfield(bf,score_field)
        warning('Best-fit selection: formal score %s is unavailable in %s.',score_field,data_field);
        return
    end

    scores = bf.(score_field);
    scores = scores(:);
    scores(~isfinite(scores)) = Inf;

    if isempty(scores) || all(isinf(scores))
        warning('Best-fit selection: no valid finite %s scores in %s.',score_field,data_field);
        return
    end

    [~,idx] = min(scores);

end
