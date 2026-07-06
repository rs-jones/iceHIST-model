%% IMPORT ICE-SURFACE HISTORIES FOR THE ICESURFACE MODEL
%
% Imports one or more externally generated ice-surface histories and saves
% them in the format used by the IceSurface model family.
%
% Imported histories can be used by:
%
%   Model_icesurface_core.m
%   Model_icesurface_transect.m
%   Model_icesurface_core_transect.m
%   Model_icesurface_imported_ensemble_weights.m
%
% Each imported history should describe ice-surface elevation through time.
% The saved structure is used later to calculate exposure/burial state and
% cover depth relative to sample or site elevation.
%
% User-facing times should be supplied in ka before present unless otherwise
% specified below. Internally, IceSurface model calculations use years before
% present.
%
% Part of the iceHIST model suite,
% by Richard Selwyn Jones, Monash University
%
%
%% Input file and import settings (USER ACTION REQUIRED)

clear; % Start fresh
addpath(genpath(pwd))

data_name = 'exampleIceSurfaceEnsemble'; % USER ACTION REQUIRED: Base name for input and output files
    % The script will save [data_name '.mat'] unless output_name is set below.

input_mode = 'column_ensemble'; % USER ACTION REQUIRED: 'single_file', 'column_ensemble', or 'folder_ensemble'
    % 'single_file'     = one file with [time yr BP, ice surface m]
    % 'column_ensemble' = one file with [time yr BP, member1, member2, ...]
    % 'folder_ensemble' = a folder containing multiple files, each with
    %                     [time yr BP, ice surface m]

input_file = [data_name '.csv']; % USER ACTION REQUIRED: Input file for single_file or column_ensemble
    % Accepted formats depend on readmatrix, e.g. .csv, .txt, .xlsx.

input_folder = 'IceSurface_input_histories'; % USER ACTION REQUIRED
    % All .csv, .txt, and .xlsx files in this folder will be imported in folder_ensemble mode.

output_dir = 'IceSurface_datasets'; % OPTIONAL USER MODIFICATION: Folder for output .mat file
    % The folder is created if it does not already exist.

output_name = ''; % OPTIONAL USER MODIFICATION: Output .mat filename
    % Leave empty to use [data_name '.mat'].

history_name = 'Imported ice-surface history'; % USER ACTION REQUIRED: Full descriptive name
history_short_name = 'Imported';               % USER ACTION REQUIRED: Short plotting/file label
history_unit = 'm';                            % USER ACTION REQUIRED: Ice-surface unit, usually 'm'
history_datum = 'same vertical datum as sample elevations'; % USER ACTION REQUIRED
    % Examples:
    %   'absolute elevation m a.s.l.'
    %   'height relative to modern ice surface'
    %   'model grid ice-surface elevation'

time_unit = 'yr BP'; % REQUIRED FORMAT: time must be years before present

allow_overwrite = true; % OPTIONAL USER MODIFICATION: true/false


%% Import ice-surface history or ensemble

input_mode = lower(char(input_mode));

switch input_mode

    case 'single_file'

        imported_ice_surface = import_ice_surface_read_single_history( ...
            input_folder,input_file,history_name,history_short_name,history_unit,history_datum);

    case 'column_ensemble'

        imported_ice_surface = import_ice_surface_read_column_ensemble( ...
            input_folder,input_file,history_name,history_short_name,history_unit,history_datum);

    case 'folder_ensemble'

        imported_ice_surface = import_ice_surface_read_folder_ensemble( ...
            input_folder,history_name,history_short_name,history_unit,history_datum);

    otherwise

        error('input_mode must be single_file, column_ensemble, or folder_ensemble.');

end

ice_surface_history = imported_ice_surface;


%% Define metadata

ice_surface_history_metadata = struct();

ice_surface_history_metadata.created = datestr(now);
ice_surface_history_metadata.data_name = data_name;
ice_surface_history_metadata.input_mode = input_mode;
ice_surface_history_metadata.input_file = input_file;
ice_surface_history_metadata.input_folder = input_folder;
ice_surface_history_metadata.name = history_name;
ice_surface_history_metadata.short_name = history_short_name;
ice_surface_history_metadata.unit = history_unit;
ice_surface_history_metadata.datum = history_datum;
ice_surface_history_metadata.time_unit = time_unit;

if iscell(imported_ice_surface)
    ice_surface_history_metadata.n_histories = numel(imported_ice_surface);
elseif isstruct(imported_ice_surface)
    ice_surface_history_metadata.n_histories = numel(imported_ice_surface);
else
    ice_surface_history_metadata.n_histories = 1;
end


%% Save imported ice-surface history

if isempty(output_name)
    output_name = [data_name '.mat'];
end

if ~endsWith(output_name,'.mat')
    output_name = [output_name '.mat'];
end

if ~exist(output_dir,'dir')
    [made_dir,msg] = mkdir(output_dir);
    if ~made_dir
        error(['Could not create output directory: ' output_dir '. ' msg]);
    end
end

out_path = fullfile(output_dir,output_name);

if isfile(out_path) && ~allow_overwrite
    error(['Output file already exists and allow_overwrite is false: ' out_path]);
end

save(out_path,'imported_ice_surface','ice_surface_history','ice_surface_history_metadata');

disp(['Created ice-surface-history driver file: ' out_path]);
disp(['  Name:        ' history_name]);
disp(['  Short name:  ' history_short_name]);
disp(['  Unit:        ' history_unit]);
disp(['  Datum:       ' history_datum]);
disp(['  Input mode:  ' input_mode]);
disp(['  n histories: ' num2str(ice_surface_history_metadata.n_histories)]);
