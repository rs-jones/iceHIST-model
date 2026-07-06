%
% sorted_data = sort_data_nuclide(in_data, N, names, nuclide_tag)
%
% Sorts in_data if multiple samples were combined for nuclide measurements.
% Duplicate measurements are identified when both nuclide concentration
% and 1-sigma uncertainty are identical.
%
% If such duplicates are found, a new data matrix is produced where each
% new row represents a unique nuclide measurement. Individual sample
% properties (depths, weights) are retained in cell arrays.
%
% INPUTS
%   in_data : numeric matrix of sample data (same format as get_data_101426)
%   N       : [N_i, dN_i] matrix for the nuclide being sorted
%   names   : cell array of sample names
%   nuclide_tag : string identifier: '10', '14', or '26'
%
% OUTPUT
%   sorted_data : struct with fields
%       .data
%       .names
%       .duplicates
%       .dup_names
%       .dup_top_z
%       .dup_bottom_z
%       .dup_weight
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite, which is built on versions of iceTEA,
% CRONUS-Earth and CRONUScalc code.
%
%
%%

function sorted_data = sort_data_nuclide(in_data, N, names, nuclide_tag)

  % Define columns
  col_topz = 9;
  col_bottz = 10;
  col_dens = 7;

  if strcmpi(nuclide_tag,'Be10')
      col_weight = 14;
  elseif strcmpi(nuclide_tag,'C14')
      col_weight = 20;
  elseif strcmpi(nuclide_tag,'Al26')
      col_weight = 26;
  else
      error('Unknown nuclide_tag.');
  end

  names = names(:);

  % Group by concentration + uncertainty pair.
  % This preserves one row per unique AMS measurement.
  [~, first_idx, group_id] = unique(N(:,1:2), 'rows', 'stable');

  n_groups = numel(first_idx);

  sorted_data.data = zeros(n_groups, size(in_data,2));
  sorted_data.names = cell(n_groups,1);
  sorted_data.duplicates = false(1,n_groups);
  sorted_data.dup_group_index = zeros(1,n_groups);

  dup_counter = 0;

  for g = 1:n_groups

      members = find(group_id == g);
      first_member = members(1);

      % Representative row for metadata and measured concentration
      sorted_data.data(g,:) = in_data(first_member,:);

      if numel(members) > 1

          dup_counter = dup_counter + 1;

          sorted_data.duplicates(g) = true;
          sorted_data.dup_group_index(g) = dup_counter;

          % Use a combined name so duplicate groups are explicit
          sorted_data.names{g} = strjoin(names(members), '+');

          % Retain per-piece geometry and mineral weight
          sorted_data.dup_names{dup_counter} = names(members);
          sorted_data.dup_top_z{dup_counter} = in_data(members,col_topz)';
          sorted_data.dup_bottom_z{dup_counter} = in_data(members,col_bottz)';
          sorted_data.(['dup_weight_' nuclide_tag]){dup_counter} = in_data(members,col_weight)';
          sorted_data.dup_density{dup_counter} = in_data(members,col_dens)';

      else

          sorted_data.names{g} = names{first_member};

      end
  end

end