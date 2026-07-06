%
% sample_data = get_data_101426(input_name)
%
% Loads measured cosmogenic nuclide data from an input .xlsx file,
% extracts sample metadata and nuclide concentrations, sorts and combines
% samples with multiple nuclide measurements, and exports all information
% to a single structured output suitable for modelling.
%
% This function supports arbitrary combinations of in situ cosmogenic
% 10Be, 14C, and/or 26Al measured in each sample. Samples may contain one,
% two, or all three nuclides. Missing nuclide data must be entered as NaN
% in the spreadsheet and are automatically ignored.
%
% The function also prepares nuclide-specific input structures compatible
% with CRONUScalc-style production rate calculations, and sorts data for
% plotting and multi-nuclide comparison.
%
% For CRONUScalc calculations, erosion rates and inheritance are assumed
% to be zero. Attenuation lengths are determined automatically using the
% Sato scaling scheme, based on the geographic location of each sample.
%
% -------------------------------------------------------------------------
% REQUIRED INPUT DATA (one row per rock sample):
%
%  1. Sample name
%  2. Latitude (decimal degrees)
%  3. Longitude (decimal degrees)
%  4. Elevation (m a.s.l.)
%  5. Atmospheric pressure (hPa; set to 0 if unknown)
%  6. Relative position (e.g. distance from ice margin or elevation above ice)
%  7. Sample thickness (cm)
%  8. Bulk density (g cm^-3)
%  9. Shielding factor (terrain, snow, etc.; unitless)
% 10. Top depth of sample (cm)
% 11. Bottom depth of sample (cm)
% 12. Year the sample was collected (calendar year)
%
% -------------------------------------------------------------------------
% NUCLIDE-SPECIFIC DATA BLOCKS (NaN if not measured):
% Later optional nuclide blocks may also be omitted from the spreadsheet if
% they are not measured; missing numeric columns are padded internally.
%
% 10Be:
% 13. 10Be concentration (atoms g^-1)
% 14. 10Be concentration uncertainty (1 sigma; atoms g^-1)
% 15. 10Be final mineral weight (g)
% 16. 10Be exposure age (mean; years) [optional]
% 17. 10Be exposure age uncertainty (internal 1 sigma; years) [optional]
% 18. 10Be exposure age uncertainty (external 1 sigma; years) [optional]
%
% 14C:
% 19. 14C concentration (atoms g^-1)
% 20. 14C concentration uncertainty (1 sigma; atoms g^-1)
% 21. 14C final mineral weight (g)
% 22. 14C exposure age (mean; years) [optional]
% 23. 14C exposure age uncertainty (internal 1 sigma; years) [optional]
% 24. 14C exposure age uncertainty (external 1 sigma; years) [optional]
%
% 26Al:
% 25. 26Al concentration (atoms g^-1)
% 26. 26Al concentration uncertainty (1 sigma; atoms g^-1)
% 27. 26Al final mineral weight (g)
% 28. 26Al exposure age (mean; years) [optional]
% 29. 26Al exposure age uncertainty (internal 1 sigma; years) [optional]
% 30. 26Al exposure age uncertainty (external 1 sigma; years) [optional]
%
% -------------------------------------------------------------------------
% OPTIONAL METADATA:
%
% 31. Scaling model used (e.g. 'DE','DU','LI','ST','LM','LSD','LSDn').
%     If provided, the same scaling model is assumed for all samples.
%
%
% Exposure ages are not required for forward modelling, but may be used
% by specific model configurations for comparison, calibration, or
% sensitivity analyses.
%
% -------------------------------------------------------------------------
% OUTPUT:
%
% sample_data – structure containing:
%   - sample-level metadata
%   - nuclide-specific concentrations, uncertainties, and mineral weights
%   - logical flags indicating which nuclides are present
%   - depth information in cm and g cm^-2
%   - CRONUScalc-compatible input arrays for each nuclide
%
% -------------------------------------------------------------------------
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite, which is built on iceTEA, CRONUS-Earth
% and CRONUScalc code.
%
%
%%

function sample_data = get_data_101426(input_name)

disp('Loading measured nuclide data...');

% Load data
[in_data,in_txt,~] = xlsread([input_name '.xlsx']);

% xlsread returns numeric data only in in_data. If later optional nuclide
% blocks are present only as text entries such as 'NaN', Matlab may trim the
% numeric matrix before those columns. This is common for datasets with only
% 10Be and 14C, where the 26Al columns contain no numeric values. The code
% below pads in_data after the column definitions so missing optional
% columns are treated as NaN rather than causing index errors.
n_cols_txt = size(in_txt,2);

% Define columns for text fields
col_names = 1;
col_scaling = 31;

% Define columns for data fields
col_latlon = 1:2;
col_elevpress = 3:4;
col_pos = 5;
col_thk = 6;
col_dens = 7;
col_shield = 8;
col_depths = 9:10;
col_year = 11;
col_10concs = 12:13;
col_10weight = 14;
col_10ages = 15:17;
col_14concs = 18:19;
col_14weight = 20;
col_14ages = 21:23;
col_26concs = 24:25;
col_26weight = 26;
col_26ages = 27:29;


% Input checks
% Columns after 14C are optional. Do not require 26Al columns if the dataset
% contains only 10Be and/or 14C. Missing numeric columns are padded below.
if n_cols_txt > col_scaling
    error('sample input data has too many fields!');
end

if size(in_data,2) < col_10weight
    error('sample input data has too few numeric fields. At minimum, include metadata and the 10Be concentration/uncertainty/weight columns, using zeros or NaN if 10Be was not measured.');
end

% Pad the numeric matrix to the full expected numeric-column layout. This
% prevents indexing errors for datasets without 26Al, or without optional
% exposure-age fields, because the missing columns will be interpreted as
% NaN and then converted to zero for absent nuclide concentrations below.
max_expected_numeric_col = max(col_26ages);
if size(in_data,2) < max_expected_numeric_col
    in_data(:,size(in_data,2)+1:max_expected_numeric_col) = NaN;
end


n_samples = size(in_data,1);
names = in_txt(2:end,col_names)';

% Replace NaN nuclide concentrations with zero
for i = 1:n_samples
    if isnan(in_data(i,col_10concs(1))), in_data(i,col_10concs) = 0; end % 10Be
    if isnan(in_data(i,col_14concs(1))), in_data(i,col_14concs) = 0; end % 14C
    if isnan(in_data(i,col_26concs(1))), in_data(i,col_26concs) = 0; end % 26Al
end

% Determine thickness or sample depths if missing
for i = 1:n_samples
    if isempty(in_data(i,col_thk)) || in_data(i,col_thk)==0 || isnan(in_data(i,col_thk))
        in_data(i,col_thk) = in_data(i,col_depths(2)) - in_data(i,col_depths(1));
    end
    if isempty(in_data(i,col_depths(1))) || isnan(in_data(i,col_depths(1)))
        in_data(i,col_depths(1)) = in_data(i,col_depths(2)) - in_data(i,col_thk);
    end
    if isempty(in_data(i,col_depths(2))) || isnan(in_data(i,col_depths(2)))
        in_data(i,col_depths(2)) = in_data(i,col_depths(1)) + in_data(i,col_thk);
    end
end

% Logical flags for nuclides in the original spreadsheet rows
logical_10 = any(in_data(:,col_10concs(1)),2)';
logical_14 = any(in_data(:,col_14concs(1)),2)';
logical_26 = any(in_data(:,col_26concs(1)),2)';
NN = [any(logical_10),any(logical_14),any(logical_26)];

% Sort per-nuclide (duplicate AMS handling)
% Each sorted_* structure should contain one row per unique measurement
% group for that nuclide. For combined samples, sort_data_nuclide should
% store the contributing pieces in dup_* fields and use a group name such
% as 'A+B'.
if any(logical_10)
    sorted_10 = sort_data_nuclide(in_data(logical_10,:), ...
        in_data(logical_10,col_10concs), names(logical_10),'Be10');
else, sorted_10 = [];
end

if any(logical_14)
    sorted_14 = sort_data_nuclide(in_data(logical_14,:), ...
        in_data(logical_14,col_14concs), names(logical_14),'C14');
else, sorted_14 = [];
end

if any(logical_26)
    sorted_26 = sort_data_nuclide(in_data(logical_26,:), ...
        in_data(logical_26,col_26concs), names(logical_26),'Al26');
else, sorted_26 = [];
end


% -------------------------------------------------------------------------
% Merge nuclide-specific measurement groups
% -------------------------------------------------------------------------
% Treat model rows as measurement groups, not necessarily individual rock
% pieces. This is important when different nuclides were measured on
% different combinations of pieces.
%
% Example:
%   10Be measured on pieces A+B combined -> one model row named 'A+B'
%   14C measured separately on A and B   -> two model rows named 'A' and 'B'
%
% If two nuclides share the same measurement-group name, their concentration
% data are combined into one row. If their names differ, they are retained as
% separate rows. This avoids forcing a combined 10Be value and separate 14C
% values to share one geometry.

all_names = {};
if NN(1)
    all_names = [all_names; sorted_10.names(:)];
end
if NN(2)
    all_names = [all_names; sorted_14.names(:)];
end
if NN(3)
    all_names = [all_names; sorted_26.names(:)];
end

if isempty(all_names)
    error('No measured nuclide data were found.');
end

[sorted_names,~,~] = unique(all_names,'stable');
n_sorted = numel(sorted_names);

% Build one merged numeric data matrix. Start from a representative row for
% each measurement group, clear all nuclide-specific fields, and then fill
% only the nuclide fields belonging to groups with matching names.
sorted_data = zeros(n_sorted,size(in_data,2));

for c = 1:n_sorted

    this_name = sorted_names{c};

    % Use the first available nuclide-specific row as the metadata source
    % for latitude, longitude, elevation, pressure, thickness, density,
    % shielding, depth and collection year.
    this_row = get_base_row(this_name,sorted_10,sorted_14,sorted_26,size(in_data,2));

    % Clear nuclide concentration/uncertainty/weight columns so that values
    % from a different measurement group are not accidentally inherited from
    % the representative spreadsheet row.
    this_row = clear_nuclide_columns(this_row, ...
        col_10concs,col_10weight,col_10ages, ...
        col_14concs,col_14weight,col_14ages, ...
        col_26concs,col_26weight,col_26ages);

    % Fill nuclide blocks only where the nuclide group name matches.
    this_row = fill_nuclide_columns(this_row,sorted_10,this_name,[col_10concs col_10weight col_10ages]);
    this_row = fill_nuclide_columns(this_row,sorted_14,this_name,[col_14concs col_14weight col_14ages]);
    this_row = fill_nuclide_columns(this_row,sorted_26,this_name,[col_26concs col_26weight col_26ages]);

    sorted_data(c,:) = this_row;

end


% Calculate number of sorted samples
n_sorted = size(sorted_data,1);

logical_sorted_10 = any(sorted_data(:,col_10concs(1)), 2)';
logical_sorted_14 = any(sorted_data(:,col_14concs(1)), 2)';
logical_sorted_26 = any(sorted_data(:,col_26concs(1)), 2)';


% Collate sample details
for c = 1:n_sorted

    sample_data.s{c}.name = sorted_names(c);

    % ---- Geometry & density (generic fallback) ----
    sample_data.s{c}.top_z    = sorted_data(c,col_depths(1));
    sample_data.s{c}.bottom_z = sorted_data(c,col_depths(2));
    sample_data.s{c}.density  = sorted_data(c,col_dens);

    sample_data.s{c}.top_z_gcm2 = sample_data.s{c}.top_z .* sample_data.s{c}.density;
    sample_data.s{c}.bottom_z_gcm2 = sample_data.s{c}.bottom_z .* sample_data.s{c}.density;

    % Initialise nuclide flags
    sample_data.s{c}.nuclide10 = 0;
    sample_data.s{c}.nuclide14 = 0;
    sample_data.s{c}.nuclide26 = 0;

    % ---- 10Be ----
    idx10 = get_sorted_index(sorted_10,sorted_names{c});
    if ~isempty(idx10)
        sample_data.s{c} = add_nuclide_to_sample(sample_data.s{c},sorted_10,idx10, ...
            'Be10',10,col_10concs,col_10weight,col_depths,col_dens);
    end

    % ---- 14C ----
    idx14 = get_sorted_index(sorted_14,sorted_names{c});
    if ~isempty(idx14)
        sample_data.s{c} = add_nuclide_to_sample(sample_data.s{c},sorted_14,idx14, ...
            'C14',14,col_14concs,col_14weight,col_depths,col_dens);
    end

    % ---- 26Al ----
    idx26 = get_sorted_index(sorted_26,sorted_names{c});
    if ~isempty(idx26)
        sample_data.s{c} = add_nuclide_to_sample(sample_data.s{c},sorted_26,idx26, ...
            'Al26',26,col_26concs,col_26weight,col_depths,col_dens);
    end

end


% CC matrices (CRONUScalc-compatible)

% Assume certain sample details are unknown or zero
e_rate = zeros(n_sorted,1);   % Erosion rate (mm/kyr)
inh10  = zeros(n_sorted,1);   % 10Be inheritance
inh14  = zeros(n_sorted,1);   % 14C inheritance
inh26  = zeros(n_sorted,1);   % 26Al inheritance

% Initially set attenuation length to zero
init_L = zeros(n_sorted,1);


% Build Be10-Al26-compatible matrix.
% This works for 10Be-only, 26Al-only, paired 10Be-26Al, C14-only and mixed
% datasets. Missing 10Be/26Al values are retained as zeros and ignored later
% using the nuclide logicals.
sample_data.CC.Be10Al26 = ...
    [ sorted_data(:,[col_latlon,col_elevpress,col_thk,col_dens,col_shield]), ...
      e_rate, ...
      sorted_data(:,col_10concs(1)), ...   % Be10
      sorted_data(:,col_26concs(1)), ...   % Al26
      inh10, inh26, ...
      init_L, ...
      sorted_data(:,col_depths(1)), ...
      sorted_data(:,col_year) ];    % year

% Determine atmospheric pressure
sample_data.CC.Be10Al26 = atm_pressure( ...
    sorted_data(:,1), sorted_data(:,2), sample_data.CC.Be10Al26);

% Determine attenuation lengths (Sato)
L = zeros(n_sorted,1);
for d = 1:n_sorted
    L(d,1) = attenuationlength( ...
        sample_data.CC.Be10Al26(d,1), ...
        sample_data.CC.Be10Al26(d,2), ...
        sample_data.CC.Be10Al26(d,3), ...
        sample_data.CC.Be10Al26(d,4));
end
sample_data.CC.Be10Al26(:,13) = L;


if any(logical_sorted_14)

    % Build C14 matrix
    sample_data.CC.C14 = ...
        [ sorted_data(:,[col_latlon,col_elevpress,col_thk,col_dens,col_shield]), ...
          e_rate, ...
          sorted_data(:,col_14concs(1)), ...
          inh14, ...
          init_L, ...
          sorted_data(:,col_depths(1)), ...
          sorted_data(:,col_year) ];

    sample_data.CC.C14 = atm_pressure( ...
        sorted_data(:,1), sorted_data(:,2), sample_data.CC.C14);

    % Fixed attenuation length for C-14
    sample_data.CC.C14(:,11) = 140;
end


% Uncertainty matrices

uncert_1026 = zeros(size(sample_data.CC.Be10Al26));
uncert_1026(:,9)  = sorted_data(:,col_10concs(2)); % Be uncertainty
uncert_1026(:,10) = sorted_data(:,col_26concs(2)); % Al uncertainty
uncert_1026(:,3)  = 5; % Elevation - use 5 m as default uncertainty
sample_data.CC_uncert.Be10Al26 = uncert_1026;

if isfield(sample_data.CC,'C14')
    uncert_14 = zeros(size(sample_data.CC.C14));
    uncert_14(:,9) = sorted_data(:,col_14concs(2));
    uncert_14(:,3) = 5; % Elevation - use 5 m as default uncertainty
    sample_data.CC_uncert.C14 = uncert_14;
end


% Ages struct (if ages are present)
if all(col_10ages <= size(sorted_data,2)) && any(~isnan(sorted_data(:,col_10ages(1))))
    sample_data.ages.Be10 = sorted_data(:,col_10ages);
end
if all(col_14ages <= size(sorted_data,2)) && any(~isnan(sorted_data(:,col_14ages(1))))
    sample_data.ages.C14  = sorted_data(:,col_14ages);
end
if all(col_26ages <= size(sorted_data,2)) && any(~isnan(sorted_data(:,col_26ages(1))))
    sample_data.ages.Al26 = sorted_data(:,col_26ages);
end
if size(in_txt,2) >= col_scaling && (isfield(sample_data,'ages'))
    % Scaling metadata are assumed to be common to the input file.
    % Use the first data-row value and repeat it to match the sorted/model rows.
    sample_data.ages.scaling = repmat(in_txt(2,col_scaling),n_sorted,1);
end

% Sample position
sample_data.position = sorted_data(:,col_pos)';

% Default cover depth
sample_data.cover.z = 0;

% Export nuclide logicals
% These are aligned to the sorted/merged model rows, not the original
% spreadsheet rows.
sample_data.logical_10 = logical_sorted_10;
sample_data.logical_14 = logical_sorted_14;
sample_data.logical_26 = logical_sorted_26;

% Export sample names
sample_data.names = sorted_names;

disp('done.');

end


function row = get_base_row(this_name,sorted_10,sorted_14,sorted_26,n_cols)

    % Use the first available nuclide-specific row as metadata source
    row = zeros(1,n_cols);

    idx = get_sorted_index(sorted_10,this_name);
    if ~isempty(idx)
        row = sorted_10.data(idx,:);
        return
    end

    idx = get_sorted_index(sorted_14,this_name);
    if ~isempty(idx)
        row = sorted_14.data(idx,:);
        return
    end

    idx = get_sorted_index(sorted_26,this_name);
    if ~isempty(idx)
        row = sorted_26.data(idx,:);
        return
    end

    error(['Could not find metadata row for sample/group ' this_name '.']);

end


function idx = get_sorted_index(sorted_struct,this_name)

    % Find a measurement group within a sorted_* structure
    idx = [];

    if isempty(sorted_struct)
        return
    end

    these_names = sorted_struct.names;
    if isstring(these_names)
        these_names = cellstr(these_names);
    end

    idx = find(strcmp(these_names,this_name),1);

end


function row = clear_nuclide_columns(row,col_10concs,col_10weight,col_10ages,col_14concs,col_14weight,col_14ages,col_26concs,col_26weight,col_26ages)

    % Clear nuclide concentration, uncertainty and weight fields
    zero_cols = [col_10concs col_10weight col_14concs col_14weight col_26concs col_26weight];
    zero_cols = zero_cols(zero_cols <= numel(row));
    row(zero_cols) = 0;

    % Clear exposure-age fields using NaN so they are not interpreted as
    % valid ages for rows where the nuclide is absent.
    age_cols = [col_10ages col_14ages col_26ages];
    age_cols = age_cols(age_cols <= numel(row));
    row(age_cols) = NaN;

end


function row = fill_nuclide_columns(row,sorted_struct,this_name,cols)

    % Fill a nuclide block only if the measurement-group name matches
    if isempty(sorted_struct)
        return
    end

    idx = get_sorted_index(sorted_struct,this_name);
    if isempty(idx)
        return
    end

    cols = cols(cols <= numel(row));
    row(cols) = sorted_struct.data(idx,cols);

end


function sample = add_nuclide_to_sample(sample,sorted_struct,idx,nuclide_tag,nuclide_number,col_concs,col_weight,col_depths,col_dens)

    % Add concentration, uncertainty, weight and nuclide-specific geometry to
    % one sample/model row. Nuclide-specific geometry avoids forcing
    % differently combined 10Be, 14C and 26Al measurements to share one
    % top_z/bottom_z vector.

    % Field names for each nuclide
    if nuclide_number == 10
        flag_field = 'nuclide10';
        N_field = 'N10';
        dN_field = 'dN10';
        weight_field = 'weight10';
        top_field = 'top_z_10';
        bottom_field = 'bottom_z_10';
        density_field = 'density_10';
        top_g_field = 'top_z_gcm2_10';
        bottom_g_field = 'bottom_z_gcm2_10';
        piece_field = 'piece_names_10';
    elseif nuclide_number == 14
        flag_field = 'nuclide14';
        N_field = 'N14';
        dN_field = 'dN14';
        weight_field = 'weight14';
        top_field = 'top_z_14';
        bottom_field = 'bottom_z_14';
        density_field = 'density_14';
        top_g_field = 'top_z_gcm2_14';
        bottom_g_field = 'bottom_z_gcm2_14';
        piece_field = 'piece_names_14';
    elseif nuclide_number == 26
        flag_field = 'nuclide26';
        N_field = 'N26';
        dN_field = 'dN26';
        weight_field = 'weight26';
        top_field = 'top_z_26';
        bottom_field = 'bottom_z_26';
        density_field = 'density_26';
        top_g_field = 'top_z_gcm2_26';
        bottom_g_field = 'bottom_z_gcm2_26';
        piece_field = 'piece_names_26';
    else
        error('Unsupported nuclide.');
    end

    sample.(flag_field) = 1;
    sample.(N_field) = sorted_struct.data(idx,col_concs(1));
    sample.(dN_field) = sorted_struct.data(idx,col_concs(2));

    % If this nuclide measurement is a combined duplicate group, retain the
    % per-piece geometry and mineral weights. Otherwise, use scalar geometry
    % from the representative row.
    if isfield(sorted_struct,'duplicates') && numel(sorted_struct.duplicates) >= idx && sorted_struct.duplicates(idx)

        dup_idx = get_duplicate_group_index(sorted_struct,idx);

        sample.(piece_field) = sorted_struct.dup_names{dup_idx};
        sample.(top_field) = sorted_struct.dup_top_z{dup_idx};
        sample.(bottom_field) = sorted_struct.dup_bottom_z{dup_idx};

        if isfield(sorted_struct,'dup_density') && numel(sorted_struct.dup_density) >= dup_idx
            sample.(density_field) = sorted_struct.dup_density{dup_idx};
        else
            % Fallback
            sample.(density_field) = sorted_struct.data(idx,col_dens) .* ones(size(sample.(top_field)));
        end

        weight_dup_field = ['dup_weight_' nuclide_tag];
        if isfield(sorted_struct,weight_dup_field)
            sample.(weight_field) = sorted_struct.(weight_dup_field){dup_idx};
        else
            % Fallback
            sample.(weight_field) = sorted_struct.data(idx,col_weight) .* ones(size(sample.(top_field)));
        end

    else

        sample.(piece_field) = sample.name;
        sample.(top_field) = sorted_struct.data(idx,col_depths(1));
        sample.(bottom_field) = sorted_struct.data(idx,col_depths(2));
        sample.(density_field) = sorted_struct.data(idx,col_dens);
        sample.(weight_field) = sorted_struct.data(idx,col_weight);

    end

    % Convert nuclide-specific depths from cm to g cm^-2
    sample.(top_g_field) = sample.(top_field) .* sample.(density_field);
    sample.(bottom_g_field) = sample.(bottom_field) .* sample.(density_field);

end


function dup_idx = get_duplicate_group_index(sorted_struct,idx)

    % Determine which dup_* cell corresponds to a duplicate row. The updated
    % sort_data_nuclide should provide dup_group_index. The fallback supports
    % the same row order if dup_group_index is absent.
    if isfield(sorted_struct,'dup_group_index')
        dup_idx = sorted_struct.dup_group_index(idx);
        if dup_idx > 0
            return
        end
    end

    dup_idx = sum(sorted_struct.duplicates(1:idx));

    if dup_idx < 1
        error('Duplicate group index could not be determined.');
    end

end
