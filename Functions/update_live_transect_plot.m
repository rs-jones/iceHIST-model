%
% transect_plot = update_live_transect_plot(transect_plot,pred_sum)
% transect_plot = update_live_transect_plot(transect_plot,pred_sum,iteration)
%
% Updates the predicted concentrations in a live transect figure created by
% initialise_live_transect_plot.m. Existing line objects are reused so MC
% iterations do not accumulate graphics objects.
%
% pred_sum must contain N10, N14 and/or N26 (atoms/g), each a vector in
% the same sample order as the measured data. A struct with .sum is also
% accepted. Only nuclides with measured observations are displayed.
%
% Optional iteration is used for the figure name and update throttling.
% To throttle, set transect_plot.update_every to an integer >= 1.
%
% Part of the iceHIST model suite.
%
%
%%
function transect_plot = update_live_transect_plot(transect_plot,pred_sum,iteration)

  if nargin < 2 || ~isstruct(transect_plot) || ~isstruct(pred_sum)
      error('Provide a live transect plot struct and a prediction struct.');
  end
  if ~isfield(transect_plot,'fig') || ~isgraphics(transect_plot.fig)
      return  % Figure was closed by the user
  end
  if nargin < 3
      iteration = [];
  end

  update_every = 1;
  if isfield(transect_plot,'update_every') && ...
          isnumeric(transect_plot.update_every) && ...
          isscalar(transect_plot.update_every) && ...
          isfinite(transect_plot.update_every) && ...
          transect_plot.update_every >= 1
      update_every = max(1,round(transect_plot.update_every));
  end
  if ~isempty(iteration) && isnumeric(iteration) && isscalar(iteration) && ...
          mod(iteration-1,update_every) ~= 0
      return
  end

  % Some engines return predN.sum; others return pred_sum directly
  if isfield(pred_sum,'sum') && isstruct(pred_sum.sum)
      pred_sum = pred_sum.sum;
  end

  fields = {'N10','N14','N26'};
  n_samples = transect_plot.n_samples;
  positions = transect_plot.positions_m;

  for k = 1:3
      h = transect_plot.pred_lines(k);
      if ~isgraphics(h)
          continue
      end

      pred = NaN(1,n_samples);
      if isfield(pred_sum,fields{k}) && ~isempty(pred_sum.(fields{k}))
          values = pred_sum.(fields{k});
          if ~isnumeric(values) || ~isvector(values) || ...
                  numel(values) ~= n_samples
              error('pred_sum.%s must contain one numeric value per transect sample.', ...
                  fields{k});
          end
          pred = double(values(:)');
      end

      % Use the measured-sample mask and preserve missing predictions as NaN
      pred(~transect_plot.valid(k,:)) = NaN;
      pred(~isfinite(pred)) = NaN;

      [sorted_pos,order] = sort(positions);
      sorted_pred = pred(order) ./ 1000;

      if strcmp(transect_plot.transect_type,'vertical')
          set(h,'XData',sorted_pred,'YData',sorted_pos);
      else
          set(h,'XData',sorted_pos,'YData',sorted_pred);
      end
  end

  if ~isempty(iteration) && isnumeric(iteration) && isscalar(iteration)
      set(transect_plot.fig,'Name', ...
          sprintf('Measured and predicted transect concentrations (MC %d)',iteration));
  end

  drawnow limitrate;

end
