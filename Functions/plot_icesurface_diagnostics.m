%
% diag_plot = plot_icesurface_diagnostics(MC_results,consistentField_toPlot,figure_save_name,results_dir)
%
% Diagnostic plots for IceSurface model outputs. These are intended to show
% the ice-surface histories implied by accepted scenarios, not just the
% resulting cosmogenic concentrations.
%
% Panels:
%   1. Minimum ice surface versus timing proxy where available.
%   2. Exposure time versus burial time.
%   3. Minimum versus maximum ice surface.
%   4. Histogram of minimum ice surface for all/accepted scenarios.
%
% This function uses summary fields saved by icesurface_core.m /
% icesurface_transect.m where available.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function diag_plot = plot_icesurface_diagnostics(MC_results,consistentField_toPlot,figure_save_name,results_dir)

  if nargin < 2 || isempty(consistentField_toPlot)
      consistentField_toPlot = choose_default_field(MC_results);
  end
  if nargin < 3
      figure_save_name = '';
  end
  if nargin < 4 || isempty(results_dir)
      results_dir = 'Results';
  end

  [result_struct,field_label] = get_result_struct(MC_results,consistentField_toPlot);
  selected = get_nested_field(MC_results,consistentField_toPlot);
  selected = logical(selected(:)');

  n = numel(selected);
  if n == 0
      error('Selected consistency field is empty.');
  end

  min_ice = get_result_vector(result_struct,'min_ice_surface_m',n);
  max_ice = get_result_vector(result_struct,'max_ice_surface_m',n);
  time_exposed = summarise_time_field(get_result_vector_or_matrix(result_struct,'time_exposed',n));
  time_buried  = summarise_time_field(get_result_vector_or_matrix(result_struct,'time_buried',n));
  start_ka = get_result_vector(result_struct,'start_time_ka_rounded',n);

  fig = figure('Name','IceSurface diagnostics','Color','w');
  tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

  nexttile
  scatter(start_ka,min_ice,20,[0.7 0.7 0.7],'filled'); hold on
  if any(selected)
      scatter(start_ka(selected),min_ice(selected),30,'g','filled');
  end
  set(gca,'XDir','reverse')
  xlabel('Model start time (ka)')
  ylabel('Minimum ice surface (m)')
  title('Minimum ice surface')
  grid on

  nexttile
  scatter(time_buried./1000,time_exposed./1000,20,[0.7 0.7 0.7],'filled'); hold on
  if any(selected)
      scatter(time_buried(selected)./1000,time_exposed(selected)./1000,30,'g','filled');
  end
  xlabel('Buried time (kyr)')
  ylabel('Exposed time (kyr)')
  title('Exposure / burial time')
  grid on

  nexttile
  scatter(min_ice,max_ice,20,[0.7 0.7 0.7],'filled'); hold on
  if any(selected)
      scatter(min_ice(selected),max_ice(selected),30,'g','filled');
  end
  xlabel('Minimum ice surface (m)')
  ylabel('Maximum ice surface (m)')
  title('Ice-surface range')
  grid on

  nexttile
  histogram(min_ice(~isnan(min_ice)),'FaceAlpha',0.35); hold on
  if any(selected)
      histogram(min_ice(selected & ~isnan(min_ice)),'FaceAlpha',0.55);
  end
  xlabel('Minimum ice surface (m)')
  ylabel('Count')
  title('Minimum ice-surface distribution')
  grid on

  sgtitle(['IceSurface diagnostics: ' strrep(field_label,'_','\_')])

  diag_plot.fig = fig;
  diag_plot.consistentField_toPlot = consistentField_toPlot;
  diag_plot.selected = selected;

  if ~isempty(figure_save_name)
      if ~exist(results_dir,'dir')
          mkdir(results_dir);
      end
      out_file = fullfile(results_dir,[figure_save_name '_icesurfaceDiagnostics.png']);
      saveas(fig,out_file);
      diag_plot.saved_file = out_file;
  end

end


function field = choose_default_field(MC_results)

  candidates = { ...
      'bestfits_combined.accepted_all', ...
      'bestfits_combined.consistent_1014', ...
      'bestfits_core.accepted_all', ...
      'bestfits_core.consistent_1014', ...
      'bestfits_transect.accepted_all', ...
      'bestfits_transect.consistent_1014'};

  for ii = 1:numel(candidates)
      try
          x = get_nested_field(MC_results,candidates{ii});
          if ~isempty(x)
              field = candidates{ii};
              return
          end
      catch
      end
  end

  error('Could not identify a suitable consistency/acceptance field.');

end


function [s,label] = get_result_struct(MC_results,field)

  parts = strsplit(field,'.');
  label = parts{1};

  if isfield(MC_results,label)
      s = MC_results.(label);
  else
      error('Could not find %s in MC_results.',label);
  end

end


function value = get_nested_field(s,field)

  parts = strsplit(field,'.');
  value = s;
  for ii = 1:numel(parts)
      value = value.(parts{ii});
  end

end


function v = get_result_vector(s,field,n)

  v = NaN(1,n);

  if isfield(s,field) && ~isempty(s.(field))
      x = s.(field);

      if ismatrix(x) && size(x,1) == n
          if size(x,2) == 1
              v = x(:)';
          else
              v = mean(x,2,'omitnan')';
          end
      else
          x = x(:)';
          v(1:min(n,numel(x))) = x(1:min(n,numel(x)));
      end
  end

end


function x = get_result_vector_or_matrix(s,field,n)

  if isfield(s,field) && ~isempty(s.(field))
      x = s.(field);
  else
      x = NaN(1,n);
  end

end


function v = summarise_time_field(x)

  if isvector(x)
      v = x(:)';
  else
      v = mean(x,2,'omitnan')';
  end

end
