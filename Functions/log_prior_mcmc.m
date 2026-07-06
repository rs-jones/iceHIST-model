%
% logp = log_prior_mcmc(params,schema)
% logp = log_prior_mcmc(params,schema,constraints)
%
% Calculates the log prior probability for an MCMC parameter struct.
% Supports uniform and log-uniform priors.
%
% constraints.enforce_duration_constraint = true prevents final-state
% duration exceeding start time when both parameters are present.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function logp = log_prior_mcmc(params,schema,constraints)

  if nargin < 3 || isempty(constraints)
      constraints = struct();
  end

  if ~isfield(constraints,'enforce_duration_constraint') || isempty(constraints.enforce_duration_constraint)
      constraints.enforce_duration_constraint = true;
  end

  logp = 0;

  for ii = 1:numel(schema)

      name = schema(ii).name;

      if ~isfield(params,name) || isempty(params.(name)) || ~isnumeric(params.(name))
          logp = -Inf;
          return
      end

      x = params.(name);
      b = schema(ii).bounds;

      if x < b(1) || x > b(2) || isnan(x)
          logp = -Inf;
          return
      end

      prior_type = lower(char(schema(ii).prior_type));

      if strcmp(prior_type,'uniform')
          if b(2) > b(1)
              logp = logp - log(b(2)-b(1));
          end

      elseif strcmp(prior_type,'log_uniform')
          if x <= 0 || b(1) <= 0 || b(2) <= 0
              logp = -Inf;
              return
          end
          logp = logp - log(x) - log(log(b(2))-log(b(1)));

      else
          error('Unsupported prior type: %s',prior_type);
      end

  end

  % Simple physical constraint for the first OneStage target. It prevents
  % the final state from lasting longer than the whole model window.
  if constraints.enforce_duration_constraint && ...
          isfield(params,'start_time_ka') && isfield(params,'final_duration_ka')
      if params.final_duration_ka > params.start_time_ka
          logp = -Inf;
          return
      end
  end


  % Linear-thinning histories cannot end before the model starts. Here
  % "thinning_end_ka" is the younger time at which thinning reaches its final
  % surface, so it must be less than or equal to start_time_ka.
  if isfield(params,'start_time_ka') && isfield(params,'thinning_end_ka')
      if params.thinning_end_ka > params.start_time_ka
          logp = -Inf;
          return
      end
  end

end
