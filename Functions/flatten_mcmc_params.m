%
% P = flatten_mcmc_params(MCMC_results)
% [P,param_names] = flatten_mcmc_params(MCMC_results)
% [P,param_names,chain_id,step_id] = flatten_mcmc_params(MCMC_results,burnin)
%
% Flattens MCMC parameter chains into a two-dimensional table-like numeric
% matrix with one row per post-burn-in chain sample and one column per
% parameter.
%
% MCMC_results.chain.params is stored as:
%   n_steps x n_parameters x n_chains
%
% Because MATLAB is column-major, do NOT flatten this array with:
%   reshape(params,[],n_parameters)
% without first permuting the dimensions. That mixes parameters between
% columns. This helper preserves parameter columns correctly.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function [P,param_names,chain_id,step_id] = flatten_mcmc_params(MCMC_results,burnin)

  if nargin < 2 || isempty(burnin)
      if isfield(MCMC_results,'mcmc_options') && isfield(MCMC_results.mcmc_options,'burnin')
          burnin = MCMC_results.mcmc_options.burnin;
      else
          burnin = 0;
      end
  end

  params = MCMC_results.chain.params;
  param_names = MCMC_results.param_names;

  n_steps = size(params,1);
  n_params = size(params,2);
  n_chains = size(params,3);

  keep_idx = (burnin+1):n_steps;
  if isempty(keep_idx)
      keep_idx = 1:n_steps;
  end

  % Keep dimensions as:
  %   step x chain x parameter
  % before reshaping to:
  %   sample x parameter
  params_keep = params(keep_idx,:,:);
  params_keep = permute(params_keep,[1 3 2]);

  P = reshape(params_keep,[],n_params);

  % Return matching chain and step identifiers, useful for diagnostics
  [step_grid,chain_grid] = ndgrid(keep_idx,1:n_chains);
  step_id = step_grid(:);
  chain_id = chain_grid(:);

end
