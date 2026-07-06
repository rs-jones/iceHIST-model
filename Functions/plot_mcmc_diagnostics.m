%
% fig_out = plot_mcmc_diagnostics(MCMC_results)
% fig_out = plot_mcmc_diagnostics(MCMC_results,save_name,results_dir)
%
% Basic diagnostic plots for the first MCMC prototype:
%   - log posterior trace;
%   - parameter traces;
%   - post-burn-in parameter histograms annotated with split R-hat/ESS where available.
%
% In the trace figure, each coloured line is one MCMC chain.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function fig_out = plot_mcmc_diagnostics(MCMC_results,save_name,results_dir)

  if nargin < 2
      save_name = '';
  end
  if nargin < 3 || isempty(results_dir)
      results_dir = 'Results';
  end

  params = MCMC_results.chain.params;
  logPost = MCMC_results.chain.logPosterior;
  param_names = MCMC_results.param_names;
  schema = MCMC_results.param_schema;
  burnin = MCMC_results.mcmc_options.burnin;

  n_steps = size(params,1);
  n_chains = size(params,3);
  n_params = numel(param_names);

  keep_idx = (burnin+1):n_steps;
  if isempty(keep_idx)
      keep_idx = 1:n_steps;
  end

  diagnostics = [];
  if isfield(MCMC_results,'summary') && isfield(MCMC_results.summary,'diagnostics')
      diagnostics = MCMC_results.summary.diagnostics;
  end

  chain_colours = lines(max(n_chains,1));

  % -----------------------------------------------------------------------
  % Trace plot
  % -----------------------------------------------------------------------
  fig_trace = figure('Name','MCMC trace diagnostics','Color','w');
  set(fig_trace,'Position',[100 100 1050 max(650,155.*(n_params+1))]);

  n_rows = n_params + 1;

  subplot(n_rows,1,1)
  hold on

  h_chain = gobjects(n_chains,1);
  for cc = 1:n_chains
      h_chain(cc) = plot(1:n_steps,logPost(:,cc),'-', ...
          'Color',chain_colours(cc,:), ...
          'DisplayName',['Chain ' num2str(cc)]);
  end

  xline(burnin,'--','Burn-in','LabelOrientation','horizontal')
  ylabel({'log'; 'posterior'},'Interpreter','none')
  title('MCMC trace diagnostics')
  box on

  if n_chains > 1
      legend(h_chain,'Location','northeast')
  end

  for pp = 1:n_params

      subplot(n_rows,1,pp+1)
      hold on

      for cc = 1:n_chains
          plot(1:n_steps,params(:,pp,cc),'-', ...
              'Color',chain_colours(cc,:))
      end

      xline(burnin,'--')
      ylabel(make_axis_label(schema(pp)),'Interpreter','none')
      box on

      if pp == n_params
          xlabel('MCMC step')
      end

  end

  % -----------------------------------------------------------------------
  % Posterior histogram plot
  % -----------------------------------------------------------------------
  fig_hist = figure('Name','MCMC posterior histograms','Color','w');

  n_cols = ceil(sqrt(n_params));
  n_rows_h = ceil(n_params./n_cols);

  for pp = 1:n_params

      subplot(n_rows_h,n_cols,pp)

      x = reshape(params(keep_idx,pp,:),[],1);
      x = x(~isnan(x));

      histogram(x,30,'FaceColor',[0.9961,0.898,0.251]);
      xlabel(make_axis_label(schema(pp)),'Interpreter','none')
      ylabel('Count')

      diag_label = make_diagnostic_label(diagnostics,pp);
      if isempty(diag_label)
          title(schema(pp).display_name,'Interpreter','none')
      else
          title({schema(pp).display_name; diag_label},'Interpreter','none')
      end

      box on

  end

  fig_out.trace_fig = fig_trace;
  fig_out.hist_fig = fig_hist;

  if ~isempty(save_name)

      results_dir = char(results_dir);

      if ~exist(results_dir,'dir')
          [made_dir,msg] = mkdir(results_dir);
          if ~made_dir
              error(['Could not create MCMC results directory: ' results_dir '. ' msg]);
          end
      end

      trace_path = fullfile(results_dir,[save_name '_MCMC_trace.png']);
      hist_path = fullfile(results_dir,[save_name '_MCMC_posteriors.png']);

      saveas(fig_trace,trace_path);
      saveas(fig_hist,hist_path);

  end

end



function diag_label = make_diagnostic_label(diagnostics,param_index)

  diag_label = '';

  if ~isstruct(diagnostics) || ~isfield(diagnostics,'available') || ~diagnostics.available
      return
  end

  rhat_txt = '';
  ess_txt = '';

  if isfield(diagnostics,'split_rhat') && numel(diagnostics.split_rhat) >= param_index && ...
          isfinite(diagnostics.split_rhat(param_index))
      rhat_txt = ['split R-hat ' num2str(diagnostics.split_rhat(param_index),'%.2f')];
  elseif isfield(diagnostics,'rhat') && numel(diagnostics.rhat) >= param_index && ...
          isfinite(diagnostics.rhat(param_index))
      rhat_txt = ['R-hat ' num2str(diagnostics.rhat(param_index),'%.2f')];
  end

  if isfield(diagnostics,'ess_bulk') && numel(diagnostics.ess_bulk) >= param_index && ...
          isfinite(diagnostics.ess_bulk(param_index))
      ess_txt = ['ESS ' num2str(diagnostics.ess_bulk(param_index),'%.0f')];
  end

  if ~isempty(rhat_txt) && ~isempty(ess_txt)
      diag_label = [rhat_txt ', ' ess_txt];
  elseif ~isempty(rhat_txt)
      diag_label = rhat_txt;
  elseif ~isempty(ess_txt)
      diag_label = ess_txt;
  end

end


function label = make_axis_label(schema_item)

  % Return a compact, multi-line label to avoid overlapping labels in tall
  % trace plots with several parameters.
  if isfield(schema_item,'units') && ~isempty(schema_item.units)
      label = {schema_item.display_name; ['(' schema_item.units ')']};
  else
      label = schema_item.display_name;
  end

end
