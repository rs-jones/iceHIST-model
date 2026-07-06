%
% params = draw_params_from_prior(schema)
% params = draw_params_from_prior(schema,n)
%
% Draws one or more parameter structs from the priors defined by a schema
% produced by build_mcmc_parameter_schema.m.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function params = draw_params_from_prior(schema,n)

  if nargin < 2 || isempty(n)
      n = 1;
  end

  params = repmat(struct(),n,1);

  for jj = 1:n

      for ii = 1:numel(schema)

          b = schema(ii).bounds;
          prior_type = lower(char(schema(ii).prior_type));

          if strcmp(prior_type,'uniform')
              value = b(1) + (b(2)-b(1)) .* rand;

          elseif strcmp(prior_type,'log_uniform')
              if b(1) <= 0 || b(2) <= 0
                  error('log_uniform prior for %s requires positive bounds.',schema(ii).name);
              end
              value = exp(log(b(1)) + (log(b(2))-log(b(1))) .* rand);

          else
              error('Unsupported prior type: %s',prior_type);
          end

          params(jj).(schema(ii).name) = value;

      end

  end

  if n == 1
      params = params(1);
  end

end
