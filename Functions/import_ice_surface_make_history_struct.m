%
% history = import_ice_surface_make_history_struct(data,history_name,history_short_name,history_unit,history_datum,source_file,member_index)
%
% Converts a two-column imported ice-surface history into the structure used
% by the IceSurface model.
%
% Input data are [time yr BP, ice-surface elevation]. Rows with NaN values
% for this member are removed before the structure is created.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function history = import_ice_surface_make_history_struct(data,history_name,history_short_name,history_unit,history_datum,source_file,member_index)

    if size(data,2) > 2
        data = data(:,1:2);
    end

    % Remove rows with NaN time or ice-surface elevation for this member
    valid = ~isnan(data(:,1)) & ~isnan(data(:,2));
    if any(~valid)
        warning('%d rows containing NaN time or ice-surface values were removed for member %d.',sum(~valid),member_index);
        data = data(valid,:);
    end

    if size(data,1) < 2
        error('Each ice-surface history must contain at least two valid time points.');
    end

    if min(data(:,1)) > 0
        warning('Ice-surface history "%s" starts at %.3g yr BP rather than 0 yr BP. The model can extend the youngest value to 0 yr BP if imported_youngest_policy = extend.',history_short_name,min(data(:,1)));
    end

    history = struct();

    history.data = data(:,1:2);
    history.time = data(:,1);
    history.time_yr = data(:,1);
    history.ice_surface_m = data(:,2);

    history.name = history_name;
    history.short_name = history_short_name;
    history.unit = char(history_unit);
    history.datum = char(history_datum);

    history.source_file = source_file;
    history.member_index = member_index;

end
