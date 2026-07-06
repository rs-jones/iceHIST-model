%
% data = import_ice_surface_read_history_numeric_file(input_file)
% data = import_ice_surface_read_history_numeric_file(input_file,input_folder)
%
% Reads and checks the numeric matrix for an imported ice-surface-history
% file.
%
% The first column is interpreted as time before present (yr BP). Additional
% columns are interpreted by the calling helper as either ice-surface values
% or ensemble members.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function data = import_ice_surface_read_history_numeric_file(input_file,input_folder)

if ~isfile(input_file)

    if ~isfile(fullfile(input_folder,input_file)) % Try with input folder

        error(['Input file not found: ' input_file]);

    else

        input_file = fullfile(input_folder,input_file);
        
    end

end

    % readmatrix is preferred for modern Matlab; xlsread is retained as a
    % fallback for older installations.
    try
        data = readmatrix(input_file);
    catch
        [data,~,~] = xlsread(input_file);
    end

    if isempty(data)
        error(['Input file did not contain any numeric data: ' input_file]);
    end

    if size(data,2) < 2
        error('Input data must contain at least two numeric columns.');
    end

    nan_time = isnan(data(:,1));
    if any(nan_time)
        warning('%d rows with NaN time values were removed from %s.',sum(nan_time),input_file);
        data = data(~nan_time,:);
    end

    if isempty(data)
        error('No valid numeric rows remain after removing NaN time values.');
    end

    % Sort from youngest to oldest so the saved imported history is tidy
    [~,sort_idx] = sort(data(:,1),'ascend');
    data = data(sort_idx,:);

    if numel(unique(data(:,1))) ~= numel(data(:,1))
        error('Input time column contains duplicate values. Please average or remove duplicate time points before saving.');
    end

end
