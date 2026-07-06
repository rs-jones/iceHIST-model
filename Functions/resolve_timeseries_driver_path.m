%
% driver_path = resolve_timeseries_driver_path(driver_name)
%
% Resolves a TimeSeries driver file name to a .mat file path.
%
% If only a file name is supplied, the function searches in the
% Timeseries_datasets folder and appends .mat when needed.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%
function driver_path = resolve_timeseries_driver_path(driver_name)

    if isstring(driver_name)
        driver_name = char(driver_name);
    end

    if isempty(fileparts(driver_name))
        candidate = fullfile('Timeseries_datasets',driver_name);
    else
        candidate = driver_name;
    end

    if isempty(regexp(candidate,'\.mat$','once'))
        candidate = [candidate '.mat'];
    end

    if exist(candidate,'file') ~= 2
        error('Could not find TimeSeries driver file: %s',candidate)
    end

    driver_path = candidate;

end
