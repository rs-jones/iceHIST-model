%
% [param_array]=param_rand_gen(min_value,max_value,rand_number)
%
% Generates an array of random values given a range for the parameter.
%
% Output is to be used to create combinations of parameters to model
% nuclide concentrations.
%
% IMPORTANT:
% Do not set the random-number seed inside this helper function.
% Set the seed once in the calling script instead, e.g.:
%
%   rng(123,'twister')        % reproducible/debugging run
%   rng('shuffle','twister')  % different random run each time
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function [param_array]=param_rand_gen(min_value,max_value,rand_number)

  % Check inputs
  if (nargin ~= 3)
    error('param_rand_gen has wrong number of inputs!');
  end

  % Determine range
  range = max_value-min_value;

  % Generate values
  param_array = range.*rand(rand_number,1) + min_value;

end