%
% history = import_ice_surface_read_single_history(input_folder,input_file,history_name,history_short_name,history_unit,history_datum)
%
% Reads one imported ice-surface-history file and returns the structure
% expected by the IceSurface model.
%
% This helper is used by Import_ice_surface_history.m for input_mode =
% 'single_file'. The file must contain at least two numeric columns:
% time before present (yr BP) and ice-surface elevation.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function history = import_ice_surface_read_single_history(input_folder,input_file,history_name,history_short_name,history_unit,history_datum)

    data = import_ice_surface_read_history_numeric_file(input_file,input_folder);

    history = import_ice_surface_make_history_struct(data,history_name,history_short_name,history_unit,history_datum,input_file,1);

end
