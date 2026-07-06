function transect_sample_positions_m = infer_transect_positions_for_plot(transect_data,inputsMC)

    if isfield(inputsMC,'sample_positions_m') && ~isempty(inputsMC.sample_positions_m) && isnumeric(inputsMC.sample_positions_m)
        transect_sample_positions_m = inputsMC.sample_positions_m(:);
        return
    end

    if isfield(transect_data,'position') && ~isempty(transect_data.position)
        transect_sample_positions_m = transect_data.position(:);
    elseif isfield(transect_data,'elevation') && ~isempty(transect_data.elevation)
        transect_sample_positions_m = transect_data.elevation(:);
    else
        error('Could not infer transect sample positions for diagnostic plot.');
    end

end