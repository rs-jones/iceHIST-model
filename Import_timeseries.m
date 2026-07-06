%% IMPORT TIME-SERIES DRIVER FOR THE TIMESERIES MODEL
%
% Imports an external time-series driver and saves it in the format used by
% the TimeSeries model family.
%
% Imported drivers can be used by:
%
%   Model_timeseries_core.m
%   Model_timeseries_transect.m
%   Model_timeseries_core_transect.m
%
% The TimeSeries model converts the imported driver into an exposure/burial
% history using a threshold fraction and start time.
%
% The imported file should contain time before present and driver values.
% User-facing times should be supplied in ka before present unless otherwise
% specified below. Internally, TimeSeries model calculations use years before
% present.
%
% Part of the iceHIST model suite,
% by Richard Selwyn Jones, Monash University
%
%
%% Input file and metadata settings (USER ACTION REQUIRED)

clear; % Start fresh

data_name = 'SST_SO_stack'; % USER ACTION REQUIRED: Base name for input and output files
    % The script will read input_file and save [data_name '.mat'] unless
    % output_name is set below.

input_file = [data_name '.xlsx']; % USER ACTION REQUIRED: Input file containing [time yr BP, value]
    % Accepted formats depend on readmatrix, e.g. .xlsx, .csv, .txt.
    % Keep the first numeric column as time in years before present.

output_dir = 'Timeseries_datasets'; % OPTIONAL USER MODIFICATION: Folder for output .mat file
    % The folder is created if it does not already exist.

output_name = ''; % OPTIONAL USER MODIFICATION: Output .mat filename
    % Leave empty to use [data_name '.mat'].

ts_name = 'Southern Ocean sea surface temperature'; % USER ACTION REQUIRED: Full name of time series
ts_short_name = 'SST_{SO}';                         % USER ACTION REQUIRED: Short plotting/file label
ts_unit = char(176) + "C";                          % USER ACTION REQUIRED: Unit of time-series values
    % Other examples:
    %   ts_name = 'LR04 benthic \delta^{18}O stack'; ts_short_name = 'LR04'; ts_unit = '\permil';
    %   ts_name = 'PD09 ice volume';                 ts_short_name = 'Ice vol'; ts_unit = 'm sea-level equivalent';
    %   ts_name = 'EDC \deltaD';                     ts_short_name = '\deltaD'; ts_unit = '\permil SMOW';

allow_overwrite = true; % OPTIONAL USER MODIFICATION: true/false


%% Create time-series driver structure

% Check input file exists
if ~isfile(input_file)
    error(['Input file not found: ' input_file]);
end

% Read numeric data. readmatrix is preferred over xlsread for modern Matlab,
% but xlsread is used as a fallback for older installations.
try
    in_data = readmatrix(input_file);
catch
    [in_data,~,~] = xlsread(input_file);
end

% Check input data
if isempty(in_data)
    error('Input file did not contain any numeric data.');
end

if size(in_data,2) < 2
    error('Input data must contain at least two numeric columns: [time yr BP, value].');
end

if size(in_data,2) > 2
    warning('Input data has more than two columns. Only the first two numeric columns will be used.');
    in_data = in_data(:,1:2);
end

% Remove rows with missing time or value
nan_rows = any(isnan(in_data(:,1:2)),2);
if any(nan_rows)
    warning('%d rows containing NaN values were removed.',sum(nan_rows));
    in_data = in_data(~nan_rows,1:2);
end

if isempty(in_data)
    error('No valid numeric rows remain after removing NaN values.');
end

% Sort from youngest to oldest. time_series_logical also checks/sorts the
% time axis, but sorting here keeps the saved driver file tidy.
[~,sort_idx] = sort(in_data(:,1),'ascend');
in_data = in_data(sort_idx,:);

% Check for duplicate time values because interpolation requires unique
% time points.
if numel(unique(in_data(:,1))) ~= numel(in_data(:,1))
    error('Input time column contains duplicate values. Please average or remove duplicate time points before saving.');
end

% Warn if record does not begin at the present. This is allowed: the model
% will extend the youngest value to 0 yr BP where required.
if min(in_data(:,1)) > 0
    warning('Time series starts at %.3g yr BP rather than 0 yr BP. The model will extend the youngest value to 0 yr BP during interpolation.',min(in_data(:,1)));
end

% Assign information
time_series = struct();
time_series.data = in_data;
time_series.name = ts_name;
time_series.short_name = ts_short_name;
time_series.unit = char(ts_unit);


%% Save imported time-series driver

if isempty(output_name)
    output_name = [data_name '.mat'];
end

if ~endsWith(output_name,'.mat')
    output_name = [output_name '.mat'];
end

if ~exist(output_dir,'dir')
    mkdir(output_dir);
end

out_path = fullfile(output_dir,output_name);

if isfile(out_path) && ~allow_overwrite
    error(['Output file already exists and allow_overwrite is false: ' out_path]);
end

save(out_path,'time_series');

disp(['Created time-series driver file: ' out_path]);
disp(['  Name:       ' time_series.name]);
disp(['  Short name: ' time_series.short_name]);
disp(['  Unit:       ' time_series.unit]);
disp(['  Time range: ' num2str(time_series.data(1,1)) ' to ' num2str(time_series.data(end,1)) ' yr BP']);
disp(['  n points:   ' num2str(size(time_series.data,1))]);
