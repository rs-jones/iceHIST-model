%
% histories = import_ice_surface_read_folder_ensemble(input_folder,history_name,history_short_name,history_unit,history_datum)
%
% Reads an ensemble of imported ice-surface histories from a folder.
%
% Each .csv, .txt, or .xlsx file in input_folder is treated as one ensemble
% member with at least two numeric columns: time before present (yr BP) and
% ice-surface elevation.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function histories = import_ice_surface_read_folder_ensemble(input_folder,history_name,history_short_name,history_unit,history_datum)

    if ~isfolder(input_folder)
        error(['Input folder not found: ' input_folder]);
    end

    files = [ ...
        dir(fullfile(input_folder,'*.csv')); ...
        dir(fullfile(input_folder,'*.txt')); ...
        dir(fullfile(input_folder,'*.xlsx')) ];

    if isempty(files)
        error(['No .csv, .txt, or .xlsx files found in input folder: ' input_folder]);
    end

    % Sort by filename for reproducibility
    [~,idx] = sort({files.name});
    files = files(idx);

    histories = cell(1,numel(files));

    for m = 1:numel(files)

        this_file = fullfile(files(m).folder,files(m).name);
        data = import_ice_surface_read_history_numeric_file(this_file);

        [~,base_name,~] = fileparts(files(m).name);

        this_name = sprintf('%s: %s',history_name,base_name);
        this_short = sprintf('%s_%d',history_short_name,m);

        histories{m} = import_ice_surface_make_history_struct( ...
            data,this_name,this_short,history_unit,history_datum,this_file,m);

    end

end
