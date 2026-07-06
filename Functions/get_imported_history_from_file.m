function imported_history = get_imported_history_from_file(imported_file)

    if isfield(imported_file,'imported_ice_surface')
        imported_history = imported_file.imported_ice_surface;
    elseif isfield(imported_file,'ice_surface')
        imported_history = imported_file.ice_surface;
    elseif isfield(imported_file,'ice_surface_history')
        imported_history = imported_file.ice_surface_history;
    elseif isfield(imported_file,'ice_surface_ensemble')
        imported_history = imported_file.ice_surface_ensemble;
    else
        error('Imported .mat file must contain imported_ice_surface, ice_surface, ice_surface_history or ice_surface_ensemble.');
    end

end