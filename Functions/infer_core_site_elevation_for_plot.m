function core_site_elevation_m = infer_core_site_elevation_for_plot(core_data,inputsMC)

    % Helper for the optional diagnostic plot. The modelling wrapper uses
    % the same logic internally when inputsMC.site_elevation_m is empty.
    if isfield(inputsMC,'site_elevation_m') && ~isempty(inputsMC.site_elevation_m) && isnumeric(inputsMC.site_elevation_m)
        if all(isfinite(inputsMC.site_elevation_m(:)))
            core_site_elevation_m = inputsMC.site_elevation_m(1);
            return
        end
    end

    possible_fields = {'elevation','position'};
    for f = 1:numel(possible_fields)
        this_field = possible_fields{f};
        if isfield(core_data,this_field) && ~isempty(core_data.(this_field)) && isnumeric(core_data.(this_field))
            core_site_elevation_m = core_data.(this_field)(1);
            return
        end
    end

    error('Could not infer core-site elevation for diagnostic plot.');

end