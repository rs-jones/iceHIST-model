%
% [new_scale,adapted,recent_acceptance] = update_mcmc_proposal_scale(current_scale,accepted_history,step_idx,mcmc_options)
%
% Burn-in proposal-scale adaptation for the MCMC samplers.
%
% This helper adjusts only the scalar multiplier applied to the per-parameter
% proposal widths. The parameter-specific widths in param_schema are left
% unchanged. By default adaptation should be used during burn-in only, so the
% post-burn-in chain is generated with a fixed proposal distribution.
%
% If the recent acceptance rate is below target_acceptance(1), the proposal
% scale is reduced. If it is above target_acceptance(2), the scale is
% increased. No change is made inside the target interval.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function [new_scale,adapted,recent_acceptance] = update_mcmc_proposal_scale(current_scale,accepted_history,step_idx,mcmc_options)

  new_scale = current_scale;
  adapted = false;
  recent_acceptance = NaN;

  if nargin < 4 || isempty(mcmc_options)
      return
  end

  if ~get_logical_option(mcmc_options,'adapt_proposal',false)
      return
  end

  adapt_interval = get_numeric_option(mcmc_options,'adapt_interval',50);
  if isempty(adapt_interval) || adapt_interval <= 0
      return
  end
  adapt_interval = max(1,round(adapt_interval));

  if step_idx <= 1 || step_idx < adapt_interval
      return
  end

  if mod(step_idx,adapt_interval) ~= 0
      return
  end

  adapt_during_burnin_only = get_logical_option(mcmc_options,'adapt_during_burnin_only',true);
  burnin = get_numeric_option(mcmc_options,'burnin',0);

  if adapt_during_burnin_only && step_idx > burnin
      return
  end

  target_acceptance = get_numeric_option(mcmc_options,'target_acceptance',[0.2 0.5]);
  if numel(target_acceptance) ~= 2 || any(~isfinite(target_acceptance))
      target_acceptance = [0.2 0.5];
  end
  target_acceptance = sort(target_acceptance(:)');

  adapt_scale_factor = get_numeric_option(mcmc_options,'adapt_scale_factor',1.25);
  if isempty(adapt_scale_factor) || ~isfinite(adapt_scale_factor) || adapt_scale_factor <= 1
      adapt_scale_factor = 1.25;
  end

  min_scale = get_numeric_option(mcmc_options,'min_proposal_scale',1e-3);
  max_scale = get_numeric_option(mcmc_options,'max_proposal_scale',100);

  if isempty(min_scale) || ~isfinite(min_scale) || min_scale <= 0
      min_scale = 1e-3;
  end
  if isempty(max_scale) || ~isfinite(max_scale) || max_scale <= min_scale
      max_scale = 100;
  end

  idx0 = max(2,step_idx-adapt_interval+1); % step 1 is the initial state, not a proposal
  idx1 = min(step_idx,numel(accepted_history));

  if idx1 < idx0
      return
  end

  recent = accepted_history(idx0:idx1);
  recent = recent(:);
  if isempty(recent)
      return
  end

  recent_acceptance = mean(double(recent));

  old_scale = new_scale;

  % Use a stronger adjustment when the recent acceptance rate is far
  % outside the target interval. This remains a simple burn-in-only heuristic
  % but helps avoid near-stuck chains in the higher-dimensional IceSurface
  % core+transect synthetic tests.
  if recent_acceptance < target_acceptance(1)
      if recent_acceptance < 0.5 .* target_acceptance(1)
          step_factor = adapt_scale_factor .^ 2;
      else
          step_factor = adapt_scale_factor;
      end
      new_scale = new_scale ./ step_factor;
  elseif recent_acceptance > target_acceptance(2)
      upper_extreme = target_acceptance(2) + 0.5 .* (1 - target_acceptance(2));
      if recent_acceptance > upper_extreme
          step_factor = adapt_scale_factor .^ 2;
      else
          step_factor = adapt_scale_factor;
      end
      new_scale = new_scale .* step_factor;
  end

  new_scale = min(max(new_scale,min_scale),max_scale);

  adapted = abs(new_scale - old_scale) > 0;

end


function val = get_logical_option(options,field_name,default_value)

  if isstruct(options) && isfield(options,field_name) && ~isempty(options.(field_name))
      val = logical(options.(field_name));
  else
      val = default_value;
  end

end


function val = get_numeric_option(options,field_name,default_value)

  if isstruct(options) && isfield(options,field_name) && ~isempty(options.(field_name))
      val = options.(field_name);
  else
      val = default_value;
  end

end
