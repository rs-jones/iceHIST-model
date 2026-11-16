%
% transect_plot = initialise_live_transect_plot(data,transect_type)
% transect_plot = initialise_live_transect_plot(data,transect_type,sample_positions_m)
%
% Creates a live transect figure with one panel per measured nuclide.
% Measured concentrations and 1-sigma uncertainties are drawn once.
% Predicted concentrations are subsequently updated in place by
% update_live_transect_plot.m.
%
% data is a cell array of sample structs in the order used by the model.
% transect_type is 'vertical' (concentration on x-axis) or 'horizontal'
% (concentration on y-axis). sample_positions_m is an optional numeric
% vector overriding positions in the sample structs.
%
% Concentrations are plotted in k atoms/g; sample positions are in m.
% This function does not calculate or modify model predictions.
%
% Part of the iceHIST model suite.
%
%
%%
function transect_plot = initialise_live_transect_plot(data,transect_type,sample_positions_m)

  if nargin < 1 || ~iscell(data) || isempty(data)
      error('data must be a non-empty cell array of transect sample structs.');
  end
  if nargin < 2 || isempty(transect_type)
      transect_type = 'vertical';
  end
  transect_type = lower(char(string(transect_type)));
  if ~ismember(transect_type,{'vertical','horizontal'})
      error('transect_type must be ''vertical'' or ''horizontal''.');
  end

  n_samples = numel(data);

  % Use the same position-field priority as the final transect plotter
  if nargin < 3 || isempty(sample_positions_m)
      sample_positions_m = NaN(1,n_samples);
      for i = 1:n_samples
          sample = data{i};
          fields = {'position','rel_position','site_elevation_m','elevation','elev'};
          for f = 1:numel(fields)
              name = fields{f};
              if isfield(sample,name) && isnumeric(sample.(name)) && ...
                      isscalar(sample.(name)) && isfinite(sample.(name))
                  sample_positions_m(i) = sample.(name);
                  break
              end
          end
      end
  end

  if ~isnumeric(sample_positions_m) || ...
          numel(sample_positions_m) ~= n_samples || ...
          any(~isfinite(sample_positions_m(:)))
      error(['All transect samples need finite positions (m). ' ...
             'Supply sample_positions_m explicitly if necessary.']);
  end
  sample_positions_m = sample_positions_m(:)';

  nuclides = [10 14 26];
  field_N = {'N10','N14','N26'};
  field_dN = {'dN10','dN14','dN26'};
  field_flag = {'nuclide10','nuclide14','nuclide26'};
  labels = {'^{10}Be','^{14}C','^{26}Al'};

  % Match the nuclide colours used by the final transect plotter
  colours = [0.208 0.475 0.694; ...
             0.86  0.098 0.106; ...
             0.962 0.479 0.000];
  pred_colour = [0.291 0.660 0.279];

  measured = NaN(3,n_samples);
  uncertainty = NaN(3,n_samples);
  valid = false(3,n_samples);

  for k = 1:3
      for i = 1:n_samples
          sample = data{i};
          has_nuclide = isfield(sample,field_N{k}) && ...
              isnumeric(sample.(field_N{k})) && ...
              isscalar(sample.(field_N{k})) && ...
              isfinite(sample.(field_N{k}));
          if isfield(sample,field_flag{k})
              has_nuclide = has_nuclide && ...
                  isscalar(sample.(field_flag{k})) && ...
                  sample.(field_flag{k}) == 1;
          end
          if ~has_nuclide
              continue
          end

          measured(k,i) = sample.(field_N{k});
          valid(k,i) = true;

          if isfield(sample,field_dN{k}) && ...
                  isnumeric(sample.(field_dN{k})) && ...
                  isscalar(sample.(field_dN{k})) && ...
                  isfinite(sample.(field_dN{k})) && ...
                  sample.(field_dN{k}) >= 0
              uncertainty(k,i) = sample.(field_dN{k});
          end
      end
  end

  active = find(any(valid,2))';
  if isempty(active)
      error('No valid 10Be, 14C or 26Al measurements found in transect data.');
  end

  fig = figure('Name','Measured and predicted transect concentrations', ...
               'NumberTitle','off');
  n_panels = numel(active);

  transect_plot = struct();
  transect_plot.fig = fig;
  transect_plot.axes = gobjects(1,3);
  transect_plot.pred_lines = gobjects(1,3);
  transect_plot.nuclides = nuclides;
  transect_plot.active_nuclides = nuclides(active);
  transect_plot.positions_m = sample_positions_m;
  transect_plot.valid = valid;
  transect_plot.measured = measured;
  transect_plot.uncertainty = uncertainty;
  transect_plot.transect_type = transect_type;
  transect_plot.n_samples = n_samples;
  transect_plot.update_every = 1;  % Increase to throttle long MC runs.

  for panel = 1:n_panels
      k = active(panel);
      ax = subplot(1,n_panels,panel,'Parent',fig);
      transect_plot.axes(k) = ax;
      hold(ax,'on');

      idx = find(valid(k,:) & isfinite(sample_positions_m));
      c = measured(k,idx) ./ 1000;
      dc = uncertainty(k,idx) ./ 1000;
      dc(~isfinite(dc)) = 0;
      pos = sample_positions_m(idx);

      % Horizontal uncertainty bars for vertical transects, and vice versa
      for j = 1:numel(idx)
          if strcmp(transect_type,'vertical')
              plot(ax,[c(j)-dc(j) c(j)+dc(j)],[pos(j) pos(j)], ...
                  '-','Color',colours(k,:),'LineWidth',1.2, ...
                  'HandleVisibility','off');
          else
              plot(ax,[pos(j) pos(j)],[c(j)-dc(j) c(j)+dc(j)], ...
                  '-','Color',colours(k,:),'LineWidth',1.2, ...
                  'HandleVisibility','off');
          end
      end

      if strcmp(transect_type,'vertical')
          plot(ax,c,pos,'o','MarkerFaceColor',colours(k,:), ...
              'MarkerEdgeColor','k','MarkerSize',5, ...
              'DisplayName','Measured');
          transect_plot.pred_lines(k) = plot(ax,NaN,NaN,'-o', ...
              'Color',pred_colour,'MarkerFaceColor',pred_colour, ...
              'MarkerSize',4,'LineWidth',1.5, ...
              'DisplayName','Current MC prediction');
          xlabel(ax,[labels{k} ' conc. (k atoms g^{-1})']);
          if panel == 1
              ylabel(ax,'Transect position / elevation (m)');
          end
      else
          plot(ax,pos,c,'o','MarkerFaceColor',colours(k,:), ...
              'MarkerEdgeColor','k','MarkerSize',5, ...
              'DisplayName','Measured');
          transect_plot.pred_lines(k) = plot(ax,NaN,NaN,'-o', ...
              'Color',pred_colour,'MarkerFaceColor',pred_colour, ...
              'MarkerSize',4,'LineWidth',1.5, ...
              'DisplayName','Current MC prediction');
          xlabel(ax,'Transect position / distance (m)');
          if panel == 1
              ylabel(ax,[labels{k} ' conc. (k atoms g^{-1})']);
          end
      end

      title(ax,labels{k});
      grid(ax,'on');
      box(ax,'on');
      hold(ax,'off');
  end

  drawnow;

end
