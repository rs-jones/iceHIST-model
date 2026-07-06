%
% proposal = propose_mcmc_params(current_params,schema)
% proposal = propose_mcmc_params(current_params,schema,proposal_scale)
%
% Gaussian random-walk proposal in the native parameter units. Bounds are not
% enforced here; log_prior_mcmc.m returns -Inf for out-of-bounds proposals.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function proposal = propose_mcmc_params(current_params,schema,proposal_scale)

  if nargin < 3 || isempty(proposal_scale)
      proposal_scale = 1;
  end

  proposal = current_params;

  for ii = 1:numel(schema)

      name = schema(ii).name;

      if ~isfield(current_params,name)
          error('Current parameter struct is missing field %s.',name);
      end

      width = schema(ii).proposal_width;

      if isempty(width)
          width = 0.05 .* (schema(ii).bounds(2)-schema(ii).bounds(1));
      end

      if width > 0
          proposal.(name) = current_params.(name) + proposal_scale .* width .* randn;
      else
          proposal.(name) = current_params.(name);
      end

  end

end
