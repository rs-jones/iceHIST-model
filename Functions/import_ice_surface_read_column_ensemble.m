%
% histories = import_ice_surface_read_column_ensemble(input_folder,input_file,history_name,history_short_name,history_unit,history_datum)
%
% Reads a column-based ensemble of imported ice-surface histories.
%
% The input file must contain [time yr BP, member1, member2, ...]. Each
% member column is converted into one IceSurface imported-history structure.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function histories = import_ice_surface_read_column_ensemble(input_folder,input_file,history_name,history_short_name,history_unit,history_datum)

    data = import_ice_surface_read_history_numeric_file(input_file,input_folder);

    if size(data,2) < 3
        error('column_ensemble input must contain [time yr BP, member1, member2, ...].');
    end

    time = data(:,1);
    n_members = size(data,2) - 1;

    histories = cell(1,n_members);

    for m = 1:n_members

        member_data = [time, data(:,m+1)];

        this_name = sprintf('%s member %d',history_name,m);
        this_short = sprintf('%s_%d',history_short_name,m);

        histories{m} = import_ice_surface_make_history_struct( ...
            member_data,this_name,this_short,history_unit,history_datum,input_file,m);

    end

end
