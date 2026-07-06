%
% pp = apply_production_rate_overrides(pp,production_rates)
%
% Applies optional user-specified production-rate constants to the physical
% parameter structure created by physpars.m / get_pars.m.
%
% This is intended for users who want to use site-specific, lab-specific or
% project-specific production rates rather than the default CRONUScalc/global
% calibration values.
%
% Recognised fields include:
%
%   production_rates.PsBe
%   production_rates.PsC
%   production_rates.PsAl
%
% and uncertainty fields:
%
%   production_rates.sigmaPsBe
%   production_rates.sigmaPsC
%   production_rates.sigmaPsAl
%
% Common aliases are also accepted, for example:
%
%   Be10, P10, P_10Be
%   C14,  P14, P_14C
%   Al26, P26, P_26Al
%
% Units should match the corresponding CRONUScalc pp fields. For PsBe, PsC
% and PsAl this means atoms g^-1 yr^-1 at the relevant reference condition
% used by the selected scaling framework.
%
% Written by Richard Selwyn Jones, Monash University
% richard.s.jones@monash.edu
% Part of the iceHIST model suite.
%
%
%%

function pp = apply_production_rate_overrides(pp,production_rates)

  if nargin < 2 || isempty(production_rates)
      pp.production_rate_source = 'default_get_pars';
      pp.production_rates_user_overridden = false;
      return
  end

  if ~isstruct(production_rates)
      error('production_rates must be a structure.');
  end

  pp.production_rate_source = get_string_field(production_rates, ...
      {'source','name','description'},'user_specified');

  % Spallogenic reference production rates
  pp = set_numeric_alias(pp,production_rates,'PsBe', ...
      {'PsBe','Be10','P10','P_10Be','P_Be10','Be10_spallation'});
  pp = set_numeric_alias(pp,production_rates,'PsC', ...
      {'PsC','C14','P14','P_14C','P_C14','C14_spallation'});
  pp = set_numeric_alias(pp,production_rates,'PsAl', ...
      {'PsAl','Al26','P26','P_26Al','P_Al26','Al26_spallation'});

  % Production-rate uncertainties
  pp = set_numeric_alias(pp,production_rates,'sigmaPsBe', ...
      {'sigmaPsBe','dPsBe','sigma_Be10','dP10','dP_10Be'});
  pp = set_numeric_alias(pp,production_rates,'sigmaPsC', ...
      {'sigmaPsC','dPsC','sigma_C14','dP14','dP_14C'});
  pp = set_numeric_alias(pp,production_rates,'sigmaPsAl', ...
      {'sigmaPsAl','dPsAl','sigma_Al26','dP26','dP_26Al'});

  % Advanced users may also override decay constants or muon parameters if
  % they deliberately provide matching field names. This is intentionally
  % conservative: only fields already present in pp are overwritten.
  optional_direct = {'lambda10Be','lambda14C','lambda26Al', ...
      'sigma010','sigma014','sigma026', ...
      'k_neg10','k_neg14','k_neg26'};

  for ii = 1:numel(optional_direct)
      f = optional_direct{ii};

      if isfield(production_rates,f) && isnumeric(production_rates.(f)) && isscalar(production_rates.(f))
          pp.(f) = production_rates.(f);
      end
  end

  pp.production_rates_user_overridden = true;

end


function pp = set_numeric_alias(pp,s,pp_field,aliases)

  for ii = 1:numel(aliases)
      f = aliases{ii};

      if isfield(s,f) && ~isempty(s.(f))
          if ~isnumeric(s.(f)) || ~isscalar(s.(f))
              error('%s must be a numeric scalar.',f);
          end

          pp.(pp_field) = s.(f);
          return
      end
  end

end


function value = get_string_field(s,aliases,default_value)

  value = default_value;

  for ii = 1:numel(aliases)
      f = aliases{ii};

      if isfield(s,f) && ~isempty(s.(f))
          value = s.(f);

          if isstring(value)
              value = char(value);
          elseif iscell(value)
              value = value{1};
          end

          return
      end
  end

end
